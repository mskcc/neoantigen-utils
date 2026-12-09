#!/usr/bin/env python3

import collections
import json
import pandas as pd
import argparse
import os
# Heavy, container-provided deps. Imported tolerantly so the module (and its
# console entry's --help/--version) load on installs without the genomics stack;
# functions that actually use them fail at call time if they are missing.
try:
    import Bio
    from Bio import pairwise2
    from Bio.pairwise2 import format_alignment
except ImportError:  # pragma: no cover - exercised only where biopython is absent
    Bio = pairwise2 = format_alignment = None
try:
    import numpy as np
except ImportError:  # pragma: no cover
    np = None
try:
    from pyensembl.genome import Genome
    from pyensembl import EnsemblRelease
except ImportError:  # pragma: no cover - exercised only where pyensembl is absent
    Genome = EnsemblRelease = None

from neoantigen_utils.generate_mut_fasta import skip_lines_start_with
from neoantigen_utils.hla_string import parse_polysolver_allele

VERSION = "1.10"


def compute_purity(tree_data):
    """Sum the raw cellular prevalences of the root clone's children.

    PhyloWGS node 0 is the germline population; the tumour clones hanging off
    it sum to the sample purity. Inclusive clone frequencies are normalised by
    this value so that the root's children sum to exactly 1.0.

    :param tree_data: one entry of summ.json's ``trees`` dict, carrying
                      ``structure`` and ``populations``
    :return: purity, strictly greater than 0
    :raises ValueError: if the tree has no root children, a root child is
                        missing from ``populations`` (or has no
                        ``cellular_prevalence`` entries), or the prevalences
                        sum to 0
    """
    roots = tree_data["structure"].get("0", [])
    try:
        purity = sum(
            tree_data["populations"][str(r)]["cellular_prevalence"][0] for r in roots
        )
    except (KeyError, IndexError) as e:
        raise ValueError(
            "Cannot compute purity: a root child clone is missing from "
            "populations, or has no cellular_prevalence entries -- the tree "
            "structure and populations disagree."
        ) from e
    if purity == 0:
        raise ValueError(
            "Cannot normalise clone frequencies: purity is 0 "
            "(no root children, or their cellular prevalences sum to 0)."
        )
    return purity


def convert_polysolver_hla(polyHLA):
    """Format one raw POLYSOLVER allele field as ``<gene>*<field1>:<field2>``.

    Shares its low-level field parsing with hla_string.parse_polysolver via
    parse_polysolver_allele rather than reimplementing it, so a future fix
    to POLYSOLVER parsing (e.g. the 3-digit-field truncation bug that
    motivated hla_string.py) applies here too. The output format differs
    ("A*02:01" here vs. "HLA-A02:01" from hla_string) because this feeds a
    different downstream consumer (the HLA_genes field of this script's
    JSON output, not netMHCpan's -a argument).

    :param polyHLA: one raw allele field, e.g. ``hla_a_02_01_01``
    :return: e.g. ``"A*02:01"``
    :raises ValueError: if ``polyHLA`` doesn't match the expected shape
    """
    parsed = parse_polysolver_allele(polyHLA)
    if parsed is None:
        raise ValueError(f"Could not parse POLYSOLVER HLA entry: {polyHLA!r}")
    gene, field1, field2 = parsed
    return f"{gene}*{field1}:{field2}"


def read_maf(maf_file):
    """Read a MAF, skipping the leading ``#version`` comment lines.

    TEMPO and Genome Nexus emit MAFs with a leading ``#version`` line. Without
    skipping it pandas infers a single column from it and every data row raises
    ``ParserError``. This delegates to
    :func:`~neoantigen_utils.generate_mut_fasta.skip_lines_start_with`, which
    consumes only the *leading* ``#`` lines; ``pd.read_csv(comment="#")`` would
    instead truncate any data row at a literal ``#`` anywhere in it, silently
    turning the remaining annotation columns into ``NaN``.

    :param maf_file: path to the MAF
    :return: the MAF as a DataFrame
    """
    return skip_lines_start_with(maf_file, "#", delimiter="\t")


def select_top_trees(trees, n):
    """Return the ``n`` tree keys from ``trees`` with the highest ``llh``.

    PhyloWGS ``llh`` is a log-likelihood; values closer to 0 indicate a
    better-fitting tree, so this sorts descending.

    :param trees: summ.json's ``trees`` dict, keyed by tree id
    :param n: number of trees to keep; if ``n`` exceeds the number of
              available trees, all tree keys are returned
    :return: list of tree keys, sorted by descending llh, length
             ``min(n, len(trees))``
    :raises ValueError: if ``n`` is negative -- a negative slice would silently
                        return the *worst*-fitting trees
    """
    # Re-validated here (in addition to the CLI's _non_negative_int argparse
    # type) so this function stays safe for callers other than main()'s
    # argparse-validated path -- e.g. tests or future direct callers.
    if n < 0:
        raise ValueError(f"top_n_trees must be >= 0, got {n}")
    return sorted(trees, key=lambda t: trees[t]["llh"], reverse=True)[:n]


def _assign_frequencies(node, start, sub_tree, tree_data, purity):
    """Set the inclusive, exclusive, and placeholder frequencies on one node.

    ``X`` is the cellular prevalence normalised by purity, with the germline
    root pinned to 1.0. ``x`` is the exclusive frequency: ``X`` less the
    inclusive frequencies of the node's children, so a leaf's ``x`` equals its
    ``X``. Children must already be populated on ``node``.

    :param node:      topology dict being built; mutated in place
    :param start:     True only for the germline root -- the single source of
                      truth for root-ness, so this agrees with the
                      ``clone_mutations`` gate in :func:`build_topology`
                      instead of re-deriving it from ``sub_tree``
    :param sub_tree:  clone id for this node
    :param tree_data: one entry of summ.json's ``trees`` dict
    :param purity:    sample purity, from :func:`compute_purity`
    :raises ValueError: if a non-root clone is missing from ``populations``
                        (or has no ``cellular_prevalence`` entries)
    """
    if start:
        node["X"] = 1.0
    else:
        try:
            node["X"] = (
                tree_data["populations"][str(sub_tree)]["cellular_prevalence"][0]
                / purity
            )
        except (KeyError, IndexError) as e:
            raise ValueError(
                f"Clone {sub_tree} is missing from this tree's populations "
                "(or has no cellular_prevalence entries); the tree structure "
                "and populations disagree."
            ) from e
    node["x"] = node["X"] - sum(c["X"] for c in node["children"])
    node["new_x"] = 0.0


def _collect_clone_mutations(sub_tree, treefile, chrom_pos_dict, mut_data):
    """Map one clone's PhyloWGS ssm ids onto MAF mutation ids.

    Individual ssms that cannot be resolved are dropped rather than aborting the
    run -- a PhyloWGS ssm may legitimately have no matching MAF record. The
    number dropped is reported so a silently truncated clone is visible in the
    log instead of only showing up as per-mutation noise.

    :param sub_tree:       clone id for this node
    :param treefile:       per-tree JSON carrying ``mut_assignments``
    :param chrom_pos_dict: mutation-name to record mapping
    :param mut_data:       parsed mutation JSON carrying ``ssms``
    :return: list of resolved mutation ids
    :raises KeyError: if the clone is absent from ``mut_assignments`` -- that
                      means the tree JSON and summ.json disagree, which would
                      silently emit a mutation-less clone if tolerated
    """
    try:
        ssms = treefile["mut_assignments"][str(sub_tree)]["ssms"]
    except KeyError as e:
        raise KeyError(
            f"Clone {sub_tree} is missing from the tree file's mut_assignments; "
            "the tree JSON and summ.json disagree on this tree's clones."
        ) from e

    ssmli = []
    dropped = 0
    for ssm in ssms:
        try:
            ssmli.append(chrom_pos_dict[mut_data["ssms"][ssm]["name"]]["id"])
        except Exception as e:
            dropped += 1
            print(f"Clone {sub_tree}: could not resolve ssm {ssm} to a mutation id")
            print(e)

    if dropped:
        print(
            f"Clone {sub_tree}: dropped {dropped} of {len(ssms)} mutations "
            "that could not be resolved."
        )
    return ssmli


def build_topology(
    sub_tree, start, tree_data, treefile, chrom_pos_dict, mut_data, purity
):
    """Recursively build one sample tree's topology dict.

    :param sub_tree:       clone id for this node
    :param start:          True only for the outermost call, forcing id 0
    :param tree_data:      one entry of summ.json's ``trees`` dict
    :param treefile:       per-tree JSON carrying ``mut_assignments``
    :param chrom_pos_dict: mutation-name to record mapping
    :param mut_data:       parsed mutation JSON carrying ``ssms``
    :param purity:         sample purity, from :func:`compute_purity`; divides
                           each non-root clone's cellular prevalence
    :return: topology dict for this node and its descendants
    """
    if start:
        sub_tree = 0

    newsubtree = {
        "clone_id": int(sub_tree),
        "clone_mutations": [],
        "children": [],
        # X, x, new_x are set below by _assign_frequencies, once children are
        # populated -- no placeholder needed here.
    }

    for item in tree_data["structure"].get(str(sub_tree), []):
        newsubtree["children"].append(
            build_topology(
                item, False, tree_data, treefile, chrom_pos_dict, mut_data, purity
            )
        )

    # The germline root carries no mutations of its own.
    if not start:
        newsubtree["clone_mutations"] = _collect_clone_mutations(
            sub_tree, treefile, chrom_pos_dict, mut_data
        )

    _assign_frequencies(newsubtree, start, sub_tree, tree_data, purity)
    return newsubtree


def find_most_similar_string(target, strings):
    max_score = -1
    max_score2 = -2
    most_similar_string = None
    most_similar_string2 = None
    first_AA_same = None
    first_AA_same_score = -1
    len_target = len(target)
    for s in strings:
        if len(s) == len_target:
            # score_only skips building every co-optimal alignment (only the
            # score was ever used); same float. Measured ~6x faster on
            # near-identical pairs, ~250x on unrelated ones (frameshift case).
            score = pairwise2.align.globalxx(target, s, score_only=True)

            if score > max_score2:

                if score > max_score:
                    max_score2 = max_score
                    most_similar_string2 = most_similar_string
                    max_score = score
                    most_similar_string = s

                else:
                    max_score2 = score
                    most_similar_string2 = s

            if target[0] == s[0]:
                if score > first_AA_same_score:
                    first_AA_same = s
                    first_AA_same_score = score

    return (
        most_similar_string,
        most_similar_string2,
        first_AA_same,
        first_AA_same_score,
        max_score,
    )


def parse_maf_mutations(mafdf):
    """Build the mutation lookups from a MAF.

    :param mafdf: MAF DataFrame from :func:`read_maf`
    :return: ``(chrom_pos_dict, mutation_list, mutation_dict)``. ``chrom_pos_dict`` is
        keyed by the PhyloWGS SSM name and its ``"id"`` is the canonical mutation ID used
        in ``mutation_list`` and the tree's ``clone_mutations``. ``mutation_dict`` maps the
        FASTA/netMHCpan ID from :func:`makeID` to a ``chrom_pos_dict`` key, which for
        deletions is NOT the canonical ID (it uses ``Start_Position - 1``).
    """
    chrom_pos_dict = {}  # Just used for mapping right now
    mutation_list = []  # Used as the output for mutations
    mutation_dict = (
        {}
    )  # Used for matching mutation without the subsititution information from netMHCpan to phyloWGS output

    for index, row in mafdf.iterrows():
        if (
            # We
            row["Variant_Type"] == "SNP"
            or row["Variant_Type"] == "DEL"
            or row["Variant_Type"] == "INS"
            or row["Variant_Type"] == "DNP"
            or row["Variant_Type"] == "TNP"
        ):
            if row["Variant_Classification"] == "Missense_Mutation":
                missense = 1

            else:
                missense = 0

            if (
                row["Variant_Type"] == "SNP"
                or row["Variant_Type"] == "DNP"
                or row["Variant_Type"] == "TNP"
            ):
                chrom_pos_dict[
                    str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"])
                    + "_"
                    + row["Reference_Allele"]
                    + "_"
                    + row["Tumor_Seq_Allele2"]
                ] = {
                    "id": str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"])
                    + "_"
                    + row["Reference_Allele"]
                    + "_"
                    + row["Tumor_Seq_Allele2"],
                    "gene": row["Hugo_Symbol"],
                    "missense": missense,
                    "transcript": row["Transcript_ID"]
                }

                mutation_list.append(
                    {
                        "id": str(row["Chromosome"])
                        + "_"
                        + str(row["Start_Position"])
                        + "_"
                        + row["Reference_Allele"]
                        + "_"
                        + row["Tumor_Seq_Allele2"],
                        "gene": row["Hugo_Symbol"],
                        "missense": missense,
                    }
                )

                mutation_dict[makeID(row)] = (
                    str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"])
                    + "_"
                    + row["Reference_Allele"]
                    + "_"
                    + row["Tumor_Seq_Allele2"]
                )

            elif row["Variant_Type"] == "DEL":
                chrom_pos_dict[
                    str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"] - 1)
                    + "_"
                    + row["Reference_Allele"]
                    + "_"
                    + "D"
                ] = {
                    "id": str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"])
                    + "_"
                    + row["Reference_Allele"]
                    + "_"
                    + "D",
                    "gene": row["Hugo_Symbol"],
                    "missense": missense,
                    "transcript": row["Transcript_ID"]
                }

                mutation_list.append(
                    {
                        "id": str(row["Chromosome"])
                        + "_"
                        + str(row["Start_Position"])
                        + "_"
                        + row["Reference_Allele"]
                        + "_"
                        + "D",
                        "gene": row["Hugo_Symbol"],
                        "missense": missense,
                    }
                )
                mutation_dict[makeID(row)] = (
                    str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"] - 1)
                    + "_"
                    + row["Reference_Allele"]
                    + "_"
                    + "D"
                )

            elif row["Variant_Type"] == "INS":
                # print(
                #     str(row["Chromosome"])
                #     + "_"
                #     + str(row["Start_Position"])
                #     + "_"
                #     + "I"
                #     + "_"
                #     + row["Tumor_Seq_Allele2"]
                # )
                chrom_pos_dict[
                    str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"])
                    + "_"
                    + "I"
                    + "_"
                    + row["Tumor_Seq_Allele2"]
                ] = {
                    "id": str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"])
                    + "_"
                    + "I"
                    + "_"
                    + row["Tumor_Seq_Allele2"],
                    "gene": row["Hugo_Symbol"],
                    "missense": missense,
                    "transcript": row["Transcript_ID"]
                }

                mutation_list.append(
                    {
                        "id": str(row["Chromosome"])
                        + "_"
                        + str(row["Start_Position"])
                        + "_"
                        + "I"
                        + "_"
                        + row["Tumor_Seq_Allele2"],
                        "gene": row["Hugo_Symbol"],
                        "missense": missense,
                    }
                )
                mutation_dict[makeID(row)] = (
                    str(row["Chromosome"])
                    + "_"
                    + str(row["Start_Position"])
                    + "_"
                    + "I"
                    + "_"
                    + row["Tumor_Seq_Allele2"]
                )

    return chrom_pos_dict, mutation_list, mutation_dict


def neoantigen_mutation_id(mut_key, mutation_dict, chrom_pos_dict):
    """Return the mutation ID a neoantigen should carry.

    It must match ``mutation_list`` and ``clone_mutations``, because compute_fitness
    attaches neoantigens to clones by this ID.

    :param mut_key: FASTA/netMHCpan mutation ID (from :func:`makeID`)
    :param mutation_dict: from :func:`parse_maf_mutations`
    :param chrom_pos_dict: from :func:`parse_maf_mutations`
    """
    return chrom_pos_dict[mutation_dict[mut_key]]["id"]


def main(args):

    with open(args.summary_file, "r") as f:
        # Load the JSON data into a dictionary
        summ_data = json.load(f)

    with open(args.mutation_file, "r") as f:
        # Load the JSON data into a dictionary
        mut_data = json.load(f)

    gene_dict = {}

    mafdf = read_maf(args.maf_file)
    chrom_pos_dict, mutation_list, mutation_dict = parse_maf_mutations(mafdf)

    outer_dict = {"id": args.id, "sample_trees": []}

    trees = summ_data["trees"]

    for tree in select_top_trees(trees, args.top_n_trees):

        inner_sample_tree_dict = {"topology": [], "score": trees[tree]["llh"]}
        with open("./" + args.tree_directory + "/" + str(tree) + ".json", "r") as f:
            # Load the JSON data into a dictionary
            treefile = json.load(f)

        try:
            purity = compute_purity(trees[tree])
        except ValueError as e:
            raise ValueError(f"Tree {tree}: {e}") from e

        bigtree = build_topology(
            tree, True, trees[tree], treefile, chrom_pos_dict, mut_data, purity
        )

        inner_sample_tree_dict["topology"] = bigtree

        outer_dict["sample_trees"].append(inner_sample_tree_dict)

    outer_dict["mutations"] = mutation_list

    # TODO format HLA_gene input data, depending on format inputted.  They should look like this A*02:01
    # this will be setup for polysolver winners output
    HLA_gene_li = []
    with open(args.HLA_genes, "r") as f:
        for line in f:
            line = line.split("\t")

            HLA_gene_li.append(convert_polysolver_hla(line[1]))
            HLA_gene_li.append(convert_polysolver_hla(line[2]))

    outer_dict["HLA_genes"] = HLA_gene_li

    if args.patient_data_file:
        # TODO format optional input data, depending on format of inputted file.  I was imagining a tsv, but can be anything
        status = 0
        OS_tmp = 0
        PFS = 0

        outer_dict["status"] = status
        outer_dict["OS"] = OS_tmp
        outer_dict["PFS"] = PFS
    else:
        outer_dict["status"] = 0
        outer_dict["OS"] = 0
        outer_dict["PFS"] = 0

    outer_dict["id"] = args.id
    outer_dict["patient"] = args.patient_id
    outer_dict["cohort"] = args.cohort

    outer_dict["neoantigens"] = []

    if args.bedpe_file:
        bedpe_list, bedpe_dict = bedpe_load(args.bedpe_file)

    bedpe_match_dict = {}

    ensembl = ensembl_load(args.release, args.gtf_file, args.cdna_file)
    neoantigen_mut_in = pd.read_csv(args.netMHCpan_MUT_input, sep="\t")
    neoantigen_WT_in = pd.read_csv(args.netMHCpan_WT_input, sep="\t")

    def find_first_difference_index(str1, str2):
        min_length = min(len(str1), len(str2))
        for i in range(min_length):
            if str1[i] != str2[i]:
                return i
        # If no difference found in the common length, return the length of the shorter string
        return min_length

    WTdict = {}
    SVWTdict = {}
    for index_WT, row_WT in neoantigen_WT_in.iterrows():
        no_positon_ID = ""
        id = ""
        wtsvid = ""
        row_WT_identity = trim_id(row_WT["Identity"])
        IDsplit = row_WT_identity.split("_")
        print(row_WT_identity)
        if len(IDsplit[0]) < 3:
            # it is from neoSV
            IDsplit = row_WT_identity.split("_")
            wtsvid = (
                IDsplit[0]
                + IDsplit[1][0:7]
                + "_"
                + str(len(row_WT["peptide"]))
                + "_"
                + row_WT["MHC"].split("-")[1].replace(":", "").replace("*", "")
                + "_"
                + str(row_WT["pos"])
            )
            no_positon_ID = (
                IDsplit[0]
                + "_"
                + IDsplit[1][0:7]
                + "_"
                + str(len(row_WT["peptide"]))
                + "_"
                + row_WT["MHC"].split("-")[1].replace(":", "").replace("*", "")
            )
            WTdict[wtsvid] = {
                "affinity": row_WT["affinity"],
                "peptide": row_WT["peptide"],
            }
            id = wtsvid
            if no_positon_ID not in WTdict:
                WTdict[no_positon_ID] = {
                    "peptides": {
                        row_WT["peptide"]: id
                    },  # This is a dict so we can match the peptide with the actual ID later
                    "affinity": row_WT["affinity"],
                }

            else:
                WTdict[no_positon_ID]["peptides"][row_WT["peptide"]] = id

        else:
            id = (
                row_WT_identity[:-2]
                + "_"
                + str(len(row_WT["peptide"]))
                + "_"
                + row_WT["MHC"].split("-")[1].replace(":", "").replace("*", "")
                + "_"
                + str(row_WT["pos"])
            )

            no_positon_ID = (
                row_WT_identity[:-2]
                + "_"
                + str(len(row_WT["peptide"]))
                + "_"
                + row_WT["MHC"].split("-")[1].replace(":", "").replace("*", "")
            )
            WTdict[id] = {"affinity": row_WT["affinity"], "peptide": row_WT["peptide"]}

            # This is used as last resort for the matching.  We will preferentially find the peptide matching in length as well as POS. Worst case we will default to the WT pos 0
            if no_positon_ID not in WTdict:
                WTdict[no_positon_ID] = {
                    "peptides": {
                        row_WT["peptide"]: id
                    },  # This is a dict so we can match the peptide with the ID later
                    "affinity": row_WT["affinity"],
                }

            else:
                WTdict[no_positon_ID]["peptides"][row_WT["peptide"]] = id

    NMD_dict = {}

    for index_mut, row_mut in neoantigen_mut_in.iterrows():
        row_MUT_identity = trim_id(row_mut["Identity"])
        IDsplit = row_MUT_identity.split("_")
        SV = False
        if row_mut["affinity"] < float(args.kD_cutoff):
            peplen = len(row_mut["peptide"])
            matchfound = False
            frameshift= False
            print(row_MUT_identity)
            if IDsplit[1][0] == "S" and IDsplit[1][1] != "p":
                # If it is a silent mutation.  Silent mutations can either be S or SY. These include intron mutations.  Splices can be Sp
                continue
            if row_MUT_identity.count("_") == 1:
                # its an SV
                SV = True
                WTid = (
                    IDsplit[0]
                    + IDsplit[1][0:8]
                    + "_"
                    + str(len(row_mut["peptide"]))
                    + "_"
                    + row_mut["MHC"].split("-")[1].replace(":", "").replace("*", "")
                    + "_"
                    + str(row_mut["pos"])
                )
                no_positon_ID = (
                    IDsplit[0]
                    + "_"
                    + IDsplit[1][0:8]
                    + "_"
                    + str(len(row_mut["peptide"]))
                    + "_"
                    + row_mut["MHC"].split("-")[1].replace(":", "").replace("*", "")
                )
                # this part makes the dict that matches this to the bedpe
                bedpe_match_dict[row_MUT_identity] = (
                    IDsplit[0] + "_" + IDsplit[1][0:4]
                )
            else:
                # first find match in WT
                WTid = (
                    row_MUT_identity[:-2]
                    + "_"
                    + str(peplen)
                    + "_"
                    + row_mut["MHC"].split("-")[1].replace(":", "").replace("*", "")
                    + "_"
                    + str(row_mut["pos"])
                )
                no_positon_ID = (
                    row_MUT_identity[:-2]
                    + "_"
                    + str(peplen)
                    + "_"
                    + row_mut["MHC"].split("-")[1].replace(":", "").replace("*", "")
                )
            if (
                 ("M" == IDsplit[1][0] and "Sp" not in row_MUT_identity)
                or SV == False
            ):
                # match
                if (
                    (WTid in WTdict)
                    and IDsplit[1][0] not in ("I", "F")
                    ):
                    #This block takes care of Missense mutations caused by polymorphisims
                    matchfound = True
                    best_pepmatch = WTdict[WTid]["peptide"]

                else:
                    # Here we take care of INDELS and everything else

                    if IDsplit[1].startswith("Fi") or IDsplit[1].startswith("Fd"):
                        frameshift = True
                    (
                        best_pepmatch,
                        best_pepmatch2,
                        first_AA_same,
                        first_AA_same_score,
                        match_score,
                    ) = find_most_similar_string(
                        row_mut["peptide"], list(WTdict[no_positon_ID]["peptides"].keys())
                    )
                    if (
                        best_pepmatch == row_mut["peptide"]
                        or best_pepmatch2 == row_mut["peptide"]
                    ):
                        # it seems this can happen where the row_mut is actually the canonical sequence.
                        # In this case we don't want to report the peptide as a neoantigen, its not neo
                        continue

                    elif best_pepmatch2 is not None and (
                        (
                            best_pepmatch[0] != row_mut["peptide"][0]
                            and best_pepmatch2[0] == row_mut["peptide"][0]
                        ) or (
                            best_pepmatch[-1] != row_mut["peptide"][-1]
                            and best_pepmatch2[-1] == row_mut["peptide"][-1]
                        )
                    ):
                        # We should preferentially match the first AA if we can.  Sometimes the pairwise alignment isnt the best at this so we do a little check here.
                        # It will also do this when the last AA of the best match doesnt match but the last A of the second best match does
                        best_pepmatch = best_pepmatch2

                    WTid = WTdict[no_positon_ID]["peptides"][best_pepmatch]
                    matchfound = True

            if matchfound == True and best_pepmatch != row_mut["peptide"]:
                mut_pos = (
                    find_first_difference_index(
                        row_mut["peptide"], best_pepmatch  # WTdict[WTid]["peptide"]
                    )
                    + 1
                )


                chrom, pos = mutation_dict[row_MUT_identity].split("_")[0:2]

                if frameshift:
                    mut_pos = "Frameshifted peptide"
                    num_windows_li = len(list(WTdict[no_positon_ID]["peptides"].values()))

                    print("FRAMESHIFT")

                    if no_positon_ID in NMD_dict:
                        #NMD must only be calculated once per mutation
                        pass
                    else:
                        split_mutation_dict_ID = mutation_dict[row_MUT_identity].split("_")
                        inserted = deleted = ""
                        if split_mutation_dict_ID[2] == "I":
                            inserted = split_mutation_dict_ID[3]
                        elif split_mutation_dict_ID[3] == "D":
                            deleted = split_mutation_dict_ID[2]
                        transcriptID = chrom_pos_dict[mutation_dict[row_MUT_identity]]["transcript"]
                        NMD_dict[no_positon_ID] = determine_NMD(chrom, pos, inserted, deleted, ensembl, transcriptID)

                else:
                    NMD_dict[no_positon_ID] = "False"

                if SV:
                    neo_dict = {
                        "id": row_MUT_identity
                        + "_"
                        + str(peplen)
                        + "_"
                        + str(row_mut["pos"])
                        + "_"
                        + row_mut["MHC"].split("-")[1].replace(":", "").replace("*", "")
                        ,
                        "mutation_id": bedpe_dict[
                            bedpe_match_dict[row_MUT_identity]
                        ].id,
                        "Gene": chrom_pos_dict[mutation_dict[row_MUT_identity]]["gene"],
                        "HLA_gene_id": row_mut["MHC"],
                        "sequence": row_mut["peptide"],
                        "WT_sequence": best_pepmatch,  # WTdict[WTid]["peptide"],
                        "mutated_position": mut_pos,
                        "Kd": float(row_mut["affinity"]),
                        "KdWT": float(WTdict[WTid]["affinity"]),
                        "NMD" : NMD_dict[no_positon_ID]
                    }
                else:
                    neo_dict = {
                        "id": row_MUT_identity
                        + "_"
                        + str(peplen)
                        + "_"
                        + str(row_mut["pos"])
                        + "_"
                        + row_mut["MHC"].split("-")[1].replace(":", "").replace("*", ""),
                        "mutation_id": neoantigen_mutation_id(
                            row_MUT_identity, mutation_dict, chrom_pos_dict
                        ),
                        "Gene": chrom_pos_dict[mutation_dict[row_MUT_identity]]["gene"],
                        "HLA_gene_id": row_mut["MHC"],
                        "sequence": row_mut["peptide"],
                        "WT_sequence": best_pepmatch,  # WTdict[WTid]["peptide"],
                        "mutated_position": mut_pos,
                        "Kd": float(row_mut["affinity"]),
                        "KdWT": float(WTdict[WTid]["affinity"]),
                        "NMD" : NMD_dict[no_positon_ID]
                    }
                outer_dict["neoantigens"].append(neo_dict)

    outjson = args.patient_id + "_" + args.id + "_" + "input.json"
    with open(outjson, "w") as tstout:
        json.dump(outer_dict, tstout, indent=1)

    report_nmd_unresolved()

# Sometimes the id is set as .*_M_1 and we want to make sure its _M, otherwise it will not match
def trim_id(id_string):
    if "_M_" in id_string:
        return id_string.partition("_M_")[0]+"_M"
    elif "_V_" in id_string:
        return id_string.partition("_V_")[0]+"_V"
    else:
        return id_string


def makeID(maf_row):
    ##ENCODING FASTA ID FOR USE IN MATCHING LATER
    ALPHABET = [
        "A",
        "B",
        "C",
        "D",
        "E",
        "F",
        "G",
        "H",
        "I",
        "J",
        "K",
        "L",
        "M",
        "N",
        "O",
        "P",
        "Q",
        "R",
        "S",
        "T",
        "U",
        "V",
        "W",
        "X",
        "Y",
        "Z",
    ]

    variant_type_map = {
            "missense_mutation": "M",
            "nonsense_mutation": "X",
            "silent_mutation": "S",
            "silent": "S",
            "frame_shift_ins": "Fi",
            "frame_shift_del": "Fd",
            "in_frame_ins": "If",
            "in_frame_del": "Id",
            "splice_site": "Sp",
        }

    position = int(str(maf_row["Start_Position"])[0:2])

    if position < 26:
        encoded_start = ALPHABET[position]
    elif position < 100:
        encoded_start = ALPHABET[position // 4]

    position = int(str(maf_row["Start_Position"])[-2:])

    if position < 26:
        encoded_end = ALPHABET[position]
    elif position < 100:
        encoded_end = ALPHABET[position // 4]

    sum_remaining = sum(int(d) for d in str(maf_row["Start_Position"])[2:-2])

    encoded_position = encoded_start + ALPHABET[sum_remaining % 26] + encoded_end

    if maf_row["Tumor_Seq_Allele2"] == "-":
        # handles deletion
        if len(maf_row["Reference_Allele"]) > 3:
            Allele2code = maf_row["Reference_Allele"][0:3]
        else:
            Allele2code = maf_row["Reference_Allele"]

    elif len(maf_row["Tumor_Seq_Allele2"]) > 1:
        # handles INS and DNP
        if len(maf_row["Tumor_Seq_Allele2"]) > 3:
            Allele2code = maf_row["Tumor_Seq_Allele2"][0:3]
        else:
            Allele2code = maf_row["Tumor_Seq_Allele2"]

    else:
        # SNPs
        Allele2code = maf_row["Tumor_Seq_Allele2"]

    if maf_row["Variant_Classification"].lower() in variant_type_map:
        identifier_key = (
            str(maf_row["Chromosome"])
            + encoded_position
            + "_"
            + variant_type_map[maf_row["Variant_Classification"].lower()]
            + Allele2code
            + "_M"  # This indicates mutated. It is added in the generateMutFasta script as well but not in this function.
        )
    else:
        identifier_key = (
            str(maf_row["Chromosome"])
            + encoded_position
            + "_"
            + "SY"
            + Allele2code
            + "_M"
        )
    return identifier_key


class VariantCallingFormat(object):
    """
    Class for storing SV information in VCF format,
    all components are in string format
    """

    def __init__(self, chrom, pos, ref, alt):
        self.chrom = chrom
        self.pos = pos
        self.ref = ref
        self.alt = alt

    def __str__(self):
        return "%s(chrom = %s, pos = %s, ref = %s, alt = %s)" % (
            self.__class__.__name__,
            self.chrom,
            self.pos,
            self.ref,
            self.alt,
        )

    def __repr__(self):
        return "%s(%s, %s, %s, %s)" % (
            self.__class__.__name__,
            self.chrom,
            self.pos,
            self.ref,
            self.alt,
        )


class BedpeFormat(object):
    """
    Class for storing SV information in BEDPE format,
    all components are in string format
    """

    def __init__(self, chrom1, pos1, strand1, chrom2, pos2, strand2, id):
        self.chrom1 = chrom1
        self.pos1 = pos1
        self.strand1 = strand1
        self.chrom2 = chrom2
        self.pos2 = pos2
        self.strand2 = strand2
        self.id = id

    def __str__(self):
        return (
            "%s(chrom1 = %s, pos1 = %s, strand1 = %s, chrom2 = %s, pos2 = %s, strand2 = %s, id = %s)"
            % (
                self.__class__.__name__,
                self.chrom1,
                self.pos1,
                self.strand1,
                self.chrom2,
                self.pos2,
                self.strand2,
                self.id,
            )
        )

    def __repr__(self):
        return "%s(%s, %s, %s, %s, %s, %s, %s)" % (
            self.__class__.__name__,
            self.chrom1,
            self.pos1,
            self.strand1,
            self.chrom2,
            self.pos2,
            self.strand2,
            self.id,
        )


def bedpe_load(filepath):
    """
    :param filepath: the absolute path of a BEDPE file
    :return: a list of BEDPE objects
    """
    bedpe_list = []
    bedpedict = {}
    filename = os.path.basename(filepath)
    line_num = 0
    print("Loading SVs from {0}.".format(filename))
    with open(filepath, "r") as f:
        header = next(f)
        header = header.rstrip().split("\t")
        for line in f:
            line_num += 1
            tmpline = line.rstrip().split("\t")
            chrom1 = tmpline[header.index("chrom1")].replace("chr", "")
            pos1 = tmpline[header.index("start1")]
            chrom2 = tmpline[header.index("chrom2")].replace("chr", "")
            pos2 = tmpline[header.index("start2")]
            strand1 = tmpline[header.index("strand1")]
            strand2 = tmpline[header.index("strand2")]
            svclass = tmpline[header.index("svclass")]
            sv_bedpe_id = tmpline[header.index("sv_id")]
            custom_id = makeID_bedpe(chrom1, pos1, svclass)
            bedpe = BedpeFormat(
                chrom1, pos1, strand1, chrom2, pos2, strand2, sv_bedpe_id
            )
            bedpe_list.append(bedpe)
            bedpedict[custom_id] = bedpe

    return bedpe_list, bedpedict


def makeID_bedpe(chrom1, pos1, svclass):
    ##ENCODING FASTA ID FOR USE IN MATCHING LATER
    ALPHABET = [
        "A",
        "B",
        "C",
        "D",
        "E",
        "F",
        "G",
        "H",
        "I",
        "J",
        "K",
        "L",
        "M",
        "N",
        "O",
        "P",
        "Q",
        "R",
        "S",
        "T",
        "U",
        "V",
        "W",
        "X",
        "Y",
        "Z",
    ]

    position = int(str(pos1)[0:2])

    if position < 26:
        encoded_start = ALPHABET[position]
    elif position < 100:
        encoded_start = ALPHABET[position // 4]

    position = int(str(pos1)[-2:])

    if position < 26:
        encoded_end = ALPHABET[position]
    elif position < 100:
        encoded_end = ALPHABET[position // 4]
    sum_remaining = sum(int(d) for d in str(pos1)[2:-2])

    encoded_position = encoded_start + ALPHABET[sum_remaining % 26] + encoded_end

    identifier_key = (
        str(chrom1)
        + "_"
        + encoded_position
        + "V"  # This indicates structural variant. It is added in the generateMutFasta script as well but not in this function.
    )

    return identifier_key


def get_exon_range(transcript):
    """
    :param transcript: transcript instance in pyensembl
    :return: exon intervals of this transcript
            from 5' to 3', exon 1, exon 2, ...
            [start, end], start < end
    """
    exon_ranges = []
    for exon in transcript.exons:
        exon_ranges.append((exon.start, exon.end))
    return exon_ranges

def get_longest_transcript(transcripts):
    """
    :param transcripts: a list of Transcript(pyensembl) instances
    :return: the longest transcript
    """
    transcripts = sorted(transcripts, key=lambda t: t.end-t.start)
    transcript = transcripts[-1]
    return transcript


def get_transcript(chrom, pos, ensembl, complete=True):
    """
    :param chrom: chromosome with no chr
    :param pos: position of mutation
    :param ensembl: Genome instance in pyensembl
    :param complete: only consider complete transcripts
    :return: firstly return the longest complete transcript,
            if there is no complete transcript and
            complete = False, return the longest transcript
    """
    transcripts = ensembl.transcripts_at_locus(contig=str(chrom), position=int(pos))
    transcripts_comp = [transcript for transcript in transcripts if transcript.complete]
    if transcripts_comp:
        return get_longest_transcript(transcripts_comp)
    else:
        if complete:
            return None
        else:
            if transcripts:
                return get_longest_transcript(transcripts)
            else:
                return None


def ensembl_load(release, gtf_file, cdna_file):
    """
    :param release: the release number in EMSEMBL, could be custom
    :param gtf_file: the path of gtf file if release == custom
    :param cdna_file: the path of cdna file if release == custom
    :param cache_dir: directory for pyensembl downloading
    :return: a Genome class in pyensembl
    """
    # if release != 'custom':
    #     print("doing a new one")
    #     ensembl = EnsemblRelease(int(release))
    #     ensembl.download()
    #     ensembl.index()

    # else:
    ensembl = Genome(gtf_path_or_url=gtf_file,
                        transcript_fasta_paths_or_urls=cdna_file,
                        reference_name='User-defined',
                        annotation_name='User-defined')
    ensembl.index()
    return ensembl



def get_exons_from_transcriptID(transcriptid, ensembl, complete=True):
    """
    :param transcriptid: transcriptid from MAF col
    :param ensembl: Genome instance in pyensembl
    :param complete: only consider complete transcripts
    :return: a list of (start, end) genomic exon ranges, ordered 5'->3'
             (transcript order). start <= end for every exon.

    pyensembl's ``Transcript.exons`` yields exons already ordered from the
    5' to the 3' end of the transcript (so for a minus-strand transcript the
    genomic coordinates run high->low across the list). Using that ordering is
    required for spliced-coordinate math to be correct on both strands.
    """
    transcript = ensembl.transcript_by_id(_strip_transcript_version(transcriptid))
    return [(exon.start, exon.end) for exon in transcript.exons]


def _strip_transcript_version(transcriptid):
    """ENST ids in a MAF may carry a version suffix (e.g. ENST0000... .3).
    pyensembl indexes them without the version, so drop it if present."""
    if transcriptid is None:
        return None
    return str(transcriptid).split(".")[0]


def _exon_len(exon):
    """Length of an exon in nt. Genomic ranges are inclusive on both ends,
    so the length is end - start + 1 (fixes the off-by-one in the original)."""
    return exon[1] - exon[0] + 1


def _spliced_offset(exons, strand, genomic_pos):
    """0-based offset of ``genomic_pos`` along the spliced transcript, measured
    from the transcript 5' end. Returns None if the position is intronic /
    outside every exon. Strand-aware: on the minus strand the 5' end of an exon
    is its high genomic coordinate.
    """
    cum = 0
    for (s, e) in exons:
        if s <= genomic_pos <= e:
            if strand == "-":
                return cum + (e - genomic_pos)
            return cum + (genomic_pos - s)
        cum += (e - s + 1)
    return None


def _locate_exon(exons, spliced_offset):
    """Given a spliced offset (5'->3'), return (exon_index, exon_start_offset)
    for the exon that contains it. If the offset is past the 3' end of the
    transcript (e.g. a PTC that would fall beyond the annotated exons) the last
    exon is returned."""
    cum = 0
    for i, (s, e) in enumerate(exons):
        length = e - s + 1
        if spliced_offset < cum + length:
            return i, cum
        cum += length
    last_len = _exon_len(exons[-1])
    return len(exons) - 1, cum - last_len


def nmd_features_at_ptc(exons, ptc_offset, start_codon_offset):
    """Feature extraction for the NMDetective-B decision tree, in spliced
    coordinates. Pure function of its inputs so it can be unit-tested without
    pyensembl.

    :param exons: list of (start, end) genomic ranges ordered 5'->3'
    :param ptc_offset: spliced offset (from the transcript 5' end, WT
                       coordinates) of the first base of the PTC
    :param start_codon_offset: spliced offset of the start codon; used to
                               measure distance of the PTC from the start codon
    :return: dict of the four classifier features
    """
    ptc_idx, ptc_exon_start_offset = _locate_exon(exons, ptc_offset)
    last_idx = len(exons) - 1

    is_last_exon = (ptc_idx == last_idx)

    # Distance of the PTC from the start codon along the spliced CDS.
    dist_from_start_nt = ptc_offset - start_codon_offset

    ptc_exon_len_nt = _exon_len(exons[ptc_idx])

    # Distance from the PTC to the final exon-exon junction (the 3' end of the
    # penultimate exon). The "50 nt rule" only applies when the PTC lies in the
    # penultimate exon and is within 50 nt (upstream) of that final junction.
    ptc_exon_end_offset = ptc_exon_start_offset + ptc_exon_len_nt - 1
    dist_to_final_junction = ptc_exon_end_offset - ptc_offset
    within_50nt_of_last_junction = (
        ptc_idx == last_idx - 1 and 0 <= dist_to_final_junction <= 50
    )

    return {
        "is_last_exon": is_last_exon,
        "dist_from_start_nt": dist_from_start_nt,
        "ptc_exon_len_nt": ptc_exon_len_nt,
        "within_50nt_of_last_junction": within_50nt_of_last_junction,
    }


class NMDUnresolvable(ValueError):
    """The variant cannot be placed on the transcript, so no PTC can be found."""


_STOP_CODONS = {"TAA", "TAG", "TGA"}
_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def _apply_indel(cdna, exons, strand, pos, inserted, deleted):
    """Apply an indel to a spliced cDNA.

    ``pos`` is the genomic (+ strand) position of the last unchanged base 5' of
    the event on the + strand: MAF ``Start_Position`` for an insertion and
    ``Start_Position - 1`` for a deletion. ``inserted``/``deleted`` are + strand
    sequences; exactly one is non-empty.

    :return: (mutant cDNA, spliced offset of the event in WT coordinates)
    :raises NMDUnresolvable: if the event is not wholly exonic and contiguous in
        the spliced transcript, or the deleted bases do not match the cDNA
    """
    pos = int(pos)
    if bool(inserted) == bool(deleted):
        raise NMDUnresolvable("need exactly one of inserted/deleted")
    if deleted:
        n = len(deleted)
        lo = _spliced_offset(exons, strand, pos + 1)
        hi = _spliced_offset(exons, strand, pos + n)
        if lo is None or hi is None:
            raise NMDUnresolvable("deletion not wholly exonic")
        start = min(lo, hi)
        if abs(hi - lo) != n - 1:
            raise NMDUnresolvable("deletion spans a splice junction")
        expected = deleted if strand == "+" else _revcomp(deleted)
        if cdna[start:start + n].upper() != expected.upper():
            raise NMDUnresolvable("deleted bases do not match the transcript")
        return cdna[:start] + cdna[start + n:], start
    # Insertion between genomic pos and pos + 1.
    left = _spliced_offset(exons, strand, pos)
    right = _spliced_offset(exons, strand, pos + 1)
    if left is None or right is None:
        raise NMDUnresolvable("insertion not flanked by exonic bases")
    if abs(right - left) != 1:
        raise NMDUnresolvable("insertion at a splice junction")
    start = max(left, right)  # first transcript offset after the insertion
    ins = inserted if strand == "+" else _revcomp(inserted)
    return cdna[:start] + ins + cdna[start:], start


def frameshift_ptc_offset(cdna, exons, strand, start_codon_offset, pos,
                          inserted, deleted):
    """Spliced offset (WT coordinates) of the first base of the PTC caused by
    an indel, found by translating the mutant transcript from the start codon.

    :return: the PTC offset, or None if the mutant reads to the end of the
             transcript without meeting a stop codon
    :raises NMDUnresolvable: if the variant cannot be placed (see
        :func:`_apply_indel`) or sits downstream of the WT stop
    """
    mutant, event = _apply_indel(cdna, exons, strand, pos, inserted, deleted)
    if event < start_codon_offset + 3:
        # The mutant start codon moves or breaks, so the WT start offset no
        # longer marks the reading frame.
        raise NMDUnresolvable("variant at or upstream of the start codon")
    len_indel = len(inserted) - len(deleted)
    ptc_mut = None
    for i in range(start_codon_offset, len(mutant) - 2, 3):
        if mutant[i:i + 3].upper() in _STOP_CODONS:
            ptc_mut = i
            break
    if ptc_mut is None:
        return None
    if ptc_mut + 3 <= event:
        # The reading frame stops before reaching the variant (e.g. a 3' UTR
        # indel): the variant causes no PTC.
        raise NMDUnresolvable("variant is downstream of the WT stop codon")
    if ptc_mut < event:
        return ptc_mut  # stop codon straddles the event
    if len_indel > 0 and ptc_mut < event + len_indel:
        return event  # stop codon starts inside the inserted bases
    return ptc_mut - len_indel


def classify_nmd(is_last_exon, dist_from_start_nt, ptc_exon_len_nt,
                 within_50nt_of_last_junction):
    """Pure NMDetective-B decision tree (Lindeboom et al. 2019).

    Four nested tests, in order, first match wins:
      1. PTC in the last exon                       -> "Last Exon"
      2. else < 150 nt from the start codon         -> "Start-proximal"
      3. else in an exon longer than 407 nt         -> "Long Exon"
      4. else within 50 nt of the final junction    -> "50nt Rule"
      5. else                                        -> "Trigger NMD"
    """
    if is_last_exon:
        return "Last Exon"
    if dist_from_start_nt < 150:
        return "Start-proximal"
    if ptc_exon_len_nt > 407:
        return "Long Exon"
    if within_50nt_of_last_junction:
        return "50nt Rule"
    return "Trigger NMD"


# Per-run tally of frameshifts whose NMD came out "False", keyed by reason.
# Exceptions other than NMDUnresolvable are keyed "unexpected <type>", so an
# API change that breaks every lookup shows up as one large count.
NMD_UNRESOLVED = collections.Counter()


def report_nmd_unresolved():
    """Print the total and per-reason count of unresolved NMD calls."""
    total = sum(NMD_UNRESOLVED.values())
    print(f"NMD unresolved: {total}")
    for reason, n in NMD_UNRESOLVED.most_common():
        print(f"  {reason}: {n}")


def _resolve_transcript(chrom, pos, ensembl, transcriptID):
    """The annotated transcript, or the longest complete transcript at the
    locus when none is annotated. None if neither resolves."""
    if transcriptID is None:
        return get_transcript(chrom, pos, ensembl)
    return ensembl.transcript_by_id(_strip_transcript_version(transcriptID))


def determine_NMD(chrom, pos, inserted, deleted, ensembl, transcriptID=None):
    """
    :param chrom: chromosome where alteration takes place
    :param pos: genomic position of the last unchanged base before the indel
                (MAF ``Start_Position`` for INS, ``Start_Position - 1`` for DEL)
    :param inserted: inserted + strand bases ("" for a deletion)
    :param deleted: deleted + strand bases ("" for an insertion)
    :param ensembl: Genome/EnsemblRelease instance in pyensembl
    :param transcriptID: transcriptID from the MAF. If it isn't annotated, use
                         the longest complete transcript at the locus.
    :return: NMDetective-B classification string; "No PTC" if the mutant
             transcript has no stop codon before its 3' end; "False" if the
             PTC cannot be localized.

    The PTC is found by applying the indel to the transcript's spliced cDNA and
    translating from the start codon to the first stop.
    """
    try:
        transcript = _resolve_transcript(chrom, pos, ensembl, transcriptID)
        if transcript is None:
            raise NMDUnresolvable("no transcript")
        exons = [(exon.start, exon.end) for exon in transcript.exons]
        cdna = transcript.sequence
        if not exons or not cdna:
            raise NMDUnresolvable("transcript has no exons or no sequence")
        if len(cdna) != sum(_exon_len(e) for e in exons):
            raise NMDUnresolvable("cDNA length does not match the exons")
        start_offsets = list(transcript.start_codon_spliced_offsets)
        if not start_offsets:
            raise NMDUnresolvable("transcript has no start codon")
        start_codon_offset = min(start_offsets)
        ptc_offset = frameshift_ptc_offset(
            cdna, exons, transcript.strand, start_codon_offset, pos,
            inserted, deleted,
        )
    except Exception as exc:
        if isinstance(exc, NMDUnresolvable):
            NMD_UNRESOLVED[str(exc)] += 1
        else:
            NMD_UNRESOLVED[f"unexpected {type(exc).__name__}"] += 1
        print(f"NMD unresolved for {chrom}:{pos} ({transcriptID}): {exc}")
        return "False"

    if ptc_offset is None:
        return "No PTC"
    return classify_nmd(
        **nmd_features_at_ptc(exons, ptc_offset, start_codon_offset)
    )


def _non_negative_int(value):
    """argparse type for a count that must not be negative.

    :param value: raw CLI string
    :return: the parsed int
    :raises argparse.ArgumentTypeError: if ``value`` is not a non-negative int
    """
    parsed = int(value)
    if parsed < 0:
        raise argparse.ArgumentTypeError(f"expected a non-negative integer, got {value}")
    return parsed


def parse_args():
    parser = argparse.ArgumentParser(description="Process input files and parameters")
    parser.add_argument("--maf_file", required=True, help="Path to the MAF file")
    parser.add_argument("--bedpe_file", required=False, help="Path to the bedpe file")
    parser.add_argument(
        "--summary_file", required=True, help="Path to the summary file"
    )
    parser.add_argument(
        "--mutation_file", required=True, help="Path to the mutation file"
    )
    parser.add_argument(
        "--tree_directory",
        required=True,
        help="Path to the tree directory containing json files",
    )
    parser.add_argument('-r', '--release', dest='release', metavar='RELEASE', default='75',
                        help='Which reference (ENSEMBL release) you want to use. Ensembl releases that'
                             'correspond to hg18/NCBI36, hg19/GRCh37, hg38/GRCh38 are 54, 75, 95.'
                             'If your data are from other species(custom), please download the gtf '
                             'file and the cdna file from ENSEMBL website ftp://ftp.ensembl.org/pub'
                             ' and specify them using --gtf-file and --cdna-file.')
    parser.add_argument('-gf', '--gtf-file', dest='gtf_file', metavar='GTF_FILE', default=None,
                        help='GTF file for the reference.')
    parser.add_argument('-cf', '--cdna-file', dest='cdna_file', metavar='CDNA_FILE', default=None,
                        help='cDNA file for the reference.')

    parser.add_argument("--id", required=True, help="ID")
    parser.add_argument("--patient_id", required=True, help="Patient ID")
    parser.add_argument("--cohort", required=True, help="Cohort")
    parser.add_argument(
        "--HLA_genes", required=True, help="Path to the file containing HLA genes"
    )
    parser.add_argument(
        "--netMHCpan_MUT_input",
        required=True,
        help="Path to the file containing MUT netmhcpan results",
    )
    parser.add_argument(
        "--netMHCpan_WT_input",
        required=True,
        help="Path to the file containing WT netmhcpan results",
    )

    parser.add_argument(
        "--patient_data_file",
        help="Path to the optional file containing status, overall survival, and PFS",
    )
    parser.add_argument(
        "-v", "--version", action="version", version="%(prog)s {}".format(VERSION)
    )

    parser.add_argument(
        "--kD_cutoff", default=500, help="Cutoff value for the kD, default is 500",
    )
    parser.add_argument(
        "--top_n_trees",
        type=_non_negative_int,
        default=10,
        help="Number of top trees (by llh, highest first) to include, default is "
        "10; pass a value larger than the tree count to keep every tree",
    )

    return parser.parse_args()


def console():
    """Zero-argument console entry point (parses argv then runs ``main``)."""
    main(parse_args())


if __name__ == "__main__":
    args = parse_args()
    print("MAF File:", args.maf_file)
    print("Summary File:", args.summary_file)
    print("Mutation File:", args.mutation_file)
    print("Tree directory:", args.tree_directory)
    print("ID:", args.id)
    print("Patient ID:", args.patient_id)
    print("Cohort:", args.cohort)
    print("HLA Genes File:", args.HLA_genes)
    print("netMHCpan Files:", args.netMHCpan_MUT_input, args.netMHCpan_WT_input)
    print("kD Cutoff Value:", args.kD_cutoff)
    print("Ensembl files:", args.gtf_file, args.cdna_file)
    if args.patient_data_file:
        print("patient_data_file File:", args.patient_data_file)

    main(args)
