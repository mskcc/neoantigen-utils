import pytest

from neoantigen_utils.generate_input import (
    _assign_frequencies,
    compute_purity,
    convert_polysolver_hla,
    select_top_trees,
)


def make_tree_data(structure, prevalences):
    """Build a minimal summ.json-shaped tree dict.

    structure:   {node_id_str: [child_id_int, ...]}
    prevalences: {node_id_str: float}  -> cellular_prevalence[0]
    """
    return {
        "structure": structure,
        "populations": {
            nid: {"cellular_prevalence": [p]} for nid, p in prevalences.items()
        },
    }


class TestComputePurity:
    def test_sums_root_children(self):
        tree_data = make_tree_data(
            structure={"0": [1, 2]},
            prevalences={"0": 1.0, "1": 0.5, "2": 0.3},
        )
        assert compute_purity(tree_data) == pytest.approx(0.8)

    def test_single_root_child(self):
        tree_data = make_tree_data(
            structure={"0": [1]},
            prevalences={"0": 1.0, "1": 0.9},
        )
        assert compute_purity(tree_data) == pytest.approx(0.9)

    def test_missing_root_key_raises(self):
        tree_data = make_tree_data(structure={}, prevalences={"0": 1.0})
        with pytest.raises(ValueError):
            compute_purity(tree_data)

    def test_empty_root_children_raises(self):
        tree_data = make_tree_data(structure={"0": []}, prevalences={"0": 1.0})
        with pytest.raises(ValueError):
            compute_purity(tree_data)

    def test_zero_prevalence_children_raises(self):
        tree_data = make_tree_data(
            structure={"0": [1]},
            prevalences={"0": 1.0, "1": 0.0},
        )
        with pytest.raises(ValueError):
            compute_purity(tree_data)

    def test_root_child_missing_from_populations_raises_contextualized_error(self):
        # structure lists clone 1 as a root child, but populations has no
        # entry for it at all -- the tree structure and populations disagree.
        tree_data = make_tree_data(structure={"0": [1]}, prevalences={"0": 1.0})
        with pytest.raises(ValueError, match="missing from populations"):
            compute_purity(tree_data)

    def test_root_child_with_no_cellular_prevalence_entries_raises(self):
        # Clone 1 is present in populations, but its cellular_prevalence list
        # is empty -- the IndexError case, not the KeyError case.
        tree_data = make_tree_data(structure={"0": [1]}, prevalences={"0": 1.0})
        tree_data["populations"]["1"] = {"cellular_prevalence": []}
        with pytest.raises(ValueError, match="missing from populations"):
            compute_purity(tree_data)


class TestAssignFrequenciesMalformedPopulations:
    def test_non_root_clone_missing_from_populations_raises_contextualized_error(self):
        node = {"children": []}
        tree_data = {"populations": {}}
        with pytest.raises(ValueError, match="missing from this tree's populations"):
            _assign_frequencies(node, False, "5", tree_data, purity=1.0)

    def test_non_root_clone_with_no_cellular_prevalence_entries_raises(self):
        node = {"children": []}
        tree_data = {"populations": {"5": {"cellular_prevalence": []}}}
        with pytest.raises(ValueError, match="missing from this tree's populations"):
            _assign_frequencies(node, False, "5", tree_data, purity=1.0)

    def test_root_gets_x_one_from_start_flag_without_consulting_populations(self):
        # Regression for the root-ness-desync fix: root-ness now comes purely
        # from the `start` flag build_topology already threads through, not
        # from re-deriving it via int(sub_tree) == 0. Proven here by giving
        # clone "0" no populations entry at all -- if root-ness were still
        # re-derived from sub_tree, this would be indistinguishable from the
        # missing-clone case above and incorrectly raise.
        node = {"children": []}
        tree_data = {"populations": {}}
        _assign_frequencies(node, True, "0", tree_data, purity=1.0)
        assert node["X"] == 1.0


class TestConvertPolysolverHla:
    """convert_polysolver_hla shares hla_string.parse_polysolver_allele's field
    parsing rather than reimplementing it -- these are a regression guard for
    that sharing, mirroring the equivalent hla_string tests."""

    def test_two_digit_second_field(self):
        assert convert_polysolver_hla("hla_a_02_01_01") == "A*02:01"

    def test_three_digit_second_field_is_not_truncated(self):
        # Not a regression guard against this function's own prior behavior --
        # its previous split('_')[2:4] logic already handled this correctly.
        # It's a guard against the *shared* parser drifting in a way that only
        # this call site's tests would catch.
        assert convert_polysolver_hla("hla_b_18_177") == "B*18:177"

    def test_unparseable_entry_raises_value_error(self):
        # The previous inline logic raised a bare, uncontextualized IndexError
        # here (list index out of range on the split result); the shared
        # parser gives a clear ValueError instead.
        with pytest.raises(ValueError, match="Could not parse"):
            convert_polysolver_hla("garbage")


from neoantigen_utils.generate_input import build_topology


# Topology: 0 -> {1 -> {2}, 3}
# Raw prevalences: 1=0.8, 2=0.5, 3=0.2  =>  purity = 0.8 + 0.2 = 1.0
FIXTURE_STRUCTURE = {"0": [1, 3], "1": [2]}
FIXTURE_PREVALENCE = {"0": 1.0, "1": 0.8, "2": 0.5, "3": 0.2}
FIXTURE_MUTATIONS = [
    # (ssm_id, chrom, pos, ref, alt, clone)
    ("s0", "1", 100, "A", "T", "1"),
    ("s1", "2", 200, "C", "G", "2"),
    ("s2", "3", 300, "G", "A", "3"),
]


def make_builder_inputs():
    """Build the five arguments build_topology needs."""
    tree_data = make_tree_data(FIXTURE_STRUCTURE, FIXTURE_PREVALENCE)

    mut_assignments = {nid: {"ssms": []} for nid in ["0", "1", "2", "3"]}
    for ssm, _, _, _, _, clone in FIXTURE_MUTATIONS:
        mut_assignments[clone]["ssms"].append(ssm)
    treefile = {"mut_assignments": mut_assignments}

    mut_data = {
        "ssms": {
            ssm: {"name": f"{c}_{p}_{r}_{a}"}
            for ssm, c, p, r, a, _ in FIXTURE_MUTATIONS
        }
    }
    chrom_pos_dict = {
        f"{c}_{p}_{r}_{a}": {"id": f"{c}_{p}_{r}_{a}"}
        for _, c, p, r, a, _ in FIXTURE_MUTATIONS
    }
    return tree_data, treefile, chrom_pos_dict, mut_data


def walk_nodes(node):
    """Yield every node in a topology dict, parents before children."""
    yield node
    for child in node.get("children", []):
        yield from walk_nodes(child)


class TestBuildTopologyStructure:
    def test_shape_and_mutations_preserved(self):
        tree_data, treefile, chrom_pos_dict, mut_data = make_builder_inputs()

        topology = build_topology(
            "0", True, tree_data, treefile, chrom_pos_dict, mut_data, purity=1.0
        )

        by_id = {n["clone_id"]: n for n in walk_nodes(topology)}
        assert set(by_id) == {0, 1, 2, 3}
        assert [c["clone_id"] for c in by_id[0]["children"]] == [1, 3]
        assert [c["clone_id"] for c in by_id[1]["children"]] == [2]
        assert by_id[2]["children"] == []
        assert by_id[3]["children"] == []

        # root carries no mutations; each other clone carries its own
        assert by_id[0]["clone_mutations"] == []
        assert by_id[1]["clone_mutations"] == ["1_100_A_T"]
        assert by_id[2]["clone_mutations"] == ["2_200_C_G"]
        assert by_id[3]["clone_mutations"] == ["3_300_G_A"]

    def test_clone_missing_from_mut_assignments_raises(self):
        """summ.json and the tree JSON disagreeing must not emit an empty clone."""
        tree_data, treefile, chrom_pos_dict, mut_data = make_builder_inputs()
        del treefile["mut_assignments"]["2"]

        with pytest.raises(KeyError, match="missing from the tree file"):
            build_topology(
                "0", True, tree_data, treefile, chrom_pos_dict, mut_data, purity=1.0
            )

    def test_unresolvable_ssm_is_dropped_not_fatal(self):
        """An ssm with no MAF record is skipped; the rest of the clone survives."""
        tree_data, treefile, chrom_pos_dict, mut_data = make_builder_inputs()
        treefile["mut_assignments"]["1"]["ssms"].append("s_unknown")

        topology = build_topology(
            "0", True, tree_data, treefile, chrom_pos_dict, mut_data, purity=1.0
        )

        by_id = {n["clone_id"]: n for n in walk_nodes(topology)}
        assert by_id[1]["clone_mutations"] == ["1_100_A_T"]

    def test_new_x_is_zero_everywhere(self):
        tree_data, treefile, chrom_pos_dict, mut_data = make_builder_inputs()

        topology = build_topology(
            "0", True, tree_data, treefile, chrom_pos_dict, mut_data, purity=1.0
        )

        for node in walk_nodes(topology):
            assert node["new_x"] == 0.0

    def test_tilde_x_is_not_emitted(self):
        # Documented known gap: we deliberately do not emit tilde_x.
        tree_data, treefile, chrom_pos_dict, mut_data = make_builder_inputs()

        topology = build_topology(
            "0", True, tree_data, treefile, chrom_pos_dict, mut_data, purity=1.0
        )

        for node in walk_nodes(topology):
            assert "tilde_x" not in node


def assert_frequency_invariants(topology):
    """Check the clone-frequency contract on a built topology.

    - root X is exactly 1.0
    - every node: x == X - sum(children X)
    - leaves: x == X
    """
    assert topology["clone_id"] == 0
    assert topology["X"] == 1.0

    for node in walk_nodes(topology):
        children = node.get("children", [])
        expected_x = node["X"] - sum(c["X"] for c in children)
        assert node["x"] == pytest.approx(expected_x), (
            f"clone {node['clone_id']}: x={node['x']} != X - sum(children X)="
            f"{expected_x}"
        )
        if not children:
            assert node["x"] == pytest.approx(node["X"])


class TestFrequencyNormalization:
    def build(self):
        tree_data, treefile, chrom_pos_dict, mut_data = make_builder_inputs()
        purity = compute_purity(tree_data)
        return build_topology(
            "0", True, tree_data, treefile, chrom_pos_dict, mut_data, purity
        )

    def test_invariants_hold(self):
        assert_frequency_invariants(self.build())

    def test_expected_values(self):
        by_id = {n["clone_id"]: n for n in walk_nodes(self.build())}

        # purity == 0.8 + 0.2 == 1.0, so X equals the raw prevalence here
        assert by_id[0]["X"] == 1.0
        assert by_id[1]["X"] == pytest.approx(0.8)
        assert by_id[2]["X"] == pytest.approx(0.5)
        assert by_id[3]["X"] == pytest.approx(0.2)

        assert by_id[0]["x"] == pytest.approx(0.0)  # 1.0 - (0.8 + 0.2)
        assert by_id[1]["x"] == pytest.approx(0.3)  # 0.8 - 0.5
        assert by_id[2]["x"] == pytest.approx(0.5)  # leaf
        assert by_id[3]["x"] == pytest.approx(0.2)  # leaf

    def test_root_children_X_sum_to_one(self):
        topology = self.build()
        assert sum(c["X"] for c in topology["children"]) == pytest.approx(1.0)

    def test_normalization_divides_by_purity(self):
        # Halve every tumour prevalence: purity halves too, so normalised X is
        # unchanged. This is what distinguishes normalised X from raw prevalence.
        tree_data = make_tree_data(
            FIXTURE_STRUCTURE,
            {"0": 1.0, "1": 0.4, "2": 0.25, "3": 0.1},
        )
        _, treefile, chrom_pos_dict, mut_data = make_builder_inputs()
        purity = compute_purity(tree_data)
        assert purity == pytest.approx(0.5)

        topology = build_topology(
            "0", True, tree_data, treefile, chrom_pos_dict, mut_data, purity
        )
        by_id = {n["clone_id"]: n for n in walk_nodes(topology)}

        assert by_id[1]["X"] == pytest.approx(0.8)
        assert by_id[2]["X"] == pytest.approx(0.5)
        assert by_id[3]["X"] == pytest.approx(0.2)
        assert_frequency_invariants(topology)


class TestSelectTopTrees:
    """PhyloWGS ``llh`` is a log-likelihood; higher (closer to 0) fits better."""

    def test_returns_top_n_sorted_by_descending_llh(self):
        """The best-fitting ``n`` trees come back, best first."""
        trees = {
            "0": {"llh": -50.0},
            "1": {"llh": -10.0},
            "2": {"llh": -30.0},
            "3": {"llh": -5.0},
        }
        assert select_top_trees(trees, 2) == ["3", "1"]

    def test_returns_all_keys_when_n_exceeds_tree_count(self):
        """Asking for more trees than exist keeps all of them, still sorted."""
        trees = {"0": {"llh": -2.0}, "1": {"llh": -1.0}}
        assert select_top_trees(trees, 10) == ["1", "0"]

    def test_n_zero_returns_empty_list(self):
        """``n = 0`` is a valid request for no trees, not an error."""
        trees = {"0": {"llh": -2.0}, "1": {"llh": -1.0}}
        assert select_top_trees(trees, 0) == []

    def test_empty_trees_returns_empty_list(self):
        """No trees in, no trees out."""
        assert select_top_trees({}, 10) == []

    def test_negative_n_raises(self):
        """A negative slice would return the *worst* trees, so reject it."""
        trees = {"0": {"llh": -2.0}, "1": {"llh": -1.0}}
        with pytest.raises(ValueError, match="must be >= 0"):
            select_top_trees(trees, -1)


class TestTopNTreesArg:
    """``--top_n_trees`` caps the emitted trees and must reject negatives."""

    def test_default_top_n_trees_is_ten(self):
        """Omitting the flag keeps the documented default of 10."""
        import sys
        from neoantigen_utils.generate_input import parse_args

        argv = [
            "prog",
            "--maf_file", "x", "--summary_file", "x", "--mutation_file", "x",
            "--tree_directory", "x", "--id", "x", "--patient_id", "x",
            "--cohort", "x", "--HLA_genes", "x",
            "--netMHCpan_MUT_input", "x", "--netMHCpan_WT_input", "x",
        ]
        old_argv = sys.argv
        sys.argv = argv
        try:
            args = parse_args()
        finally:
            sys.argv = old_argv
        assert args.top_n_trees == 10

    def test_negative_top_n_trees_is_rejected(self):
        """argparse fails fast rather than letting a negative slice through."""
        import argparse

        from neoantigen_utils.generate_input import _non_negative_int

        with pytest.raises(argparse.ArgumentTypeError):
            _non_negative_int("-1")


class TestMafCommentHandling:
    """TEMPO/Genome Nexus MAFs carry a leading ``#version`` line.

    Skipping only the leading ``#`` lines keeps a literal ``#`` inside a data
    row intact; ``pd.read_csv(comment="#")`` would truncate the row there.
    """

    MAF = (
        "#version 2.4\n"
        "Hugo_Symbol\tChromosome\tStart_Position\tVariant_Classification\n"
        "TP53\t17\t7577121\tMissense_Mutation\n"
        "KRAS\t12\t25398284\tMissense_Mutation\n"
    )

    def _write(self, tmp_path):
        maf = tmp_path / "test.maf"
        maf.write_text(self.MAF)
        return maf

    def test_commented_maf_parses(self, tmp_path):
        """The leading ``#version`` line is consumed, not parsed as a header."""
        from neoantigen_utils.generate_input import read_maf

        df = read_maf(self._write(tmp_path))
        assert list(df.columns) == [
            "Hugo_Symbol",
            "Chromosome",
            "Start_Position",
            "Variant_Classification",
        ]
        assert len(df) == 2
        assert df["Hugo_Symbol"].tolist() == ["TP53", "KRAS"]

    def test_uncommented_maf_still_parses(self, tmp_path):
        """A MAF with no comment line is unaffected."""
        from neoantigen_utils.generate_input import read_maf

        maf = tmp_path / "plain.maf"
        maf.write_text(self.MAF.split("\n", 1)[1])
        df = read_maf(maf)
        assert len(df) == 2
        assert df["Hugo_Symbol"].tolist() == ["TP53", "KRAS"]

    def test_hash_inside_a_data_row_is_preserved(self, tmp_path):
        """A literal ``#`` in an annotation field must not truncate the row."""
        from neoantigen_utils.generate_input import read_maf

        maf = tmp_path / "hash.maf"
        maf.write_text(
            "#version 2.4\n"
            "Hugo_Symbol\tNote\tVariant_Classification\n"
            "TP53\tclone #3\tMissense_Mutation\n"
        )
        df = read_maf(maf)
        assert df["Note"].tolist() == ["clone #3"]
        assert df["Variant_Classification"].tolist() == ["Missense_Mutation"]


# ---------------------------------------------------------------------------
# Neoantigen mutation_id must match the mutation list and the tree's clones.
# compute_fitness attaches neoantigens to clones by mutation_id, so a mismatch
# silently drops those neoantigens from neoantigen_load and immune fitness.
# ---------------------------------------------------------------------------

import pandas as pd

from neoantigen_utils.generate_input import (
    _collect_clone_mutations,
    makeID,
    neoantigen_mutation_id,
    parse_maf_mutations,
)


def make_maf():
    # Feature (VEP's pick) deliberately differs from Transcript_ID (the isoform
    # the peptides are built on), as it does after a Genome Nexus isoform override.
    cols = ["Hugo_Symbol", "Chromosome", "Start_Position", "Reference_Allele",
            "Tumor_Seq_Allele2", "Variant_Type", "Variant_Classification", "Feature",
            "Transcript_ID"]
    rows = [
        ["GENE1", "1", 1000, "C", "T", "SNP", "Missense_Mutation", "ENST01", "ENST91"],
        ["GENE2", "2", 2000, "AG", "-", "DEL", "Frame_Shift_Del", "ENST02", "ENST92"],
        ["GENE3", "3", 3000, "A", "-", "DEL", "Frame_Shift_Del", "ENST03", "ENST93"],
        ["GENE4", "4", 4000, "-", "T", "INS", "Frame_Shift_Ins", "ENST04", "ENST94"],
        ["GENE5", "5", 5000, "CAG", "-", "DEL", "In_Frame_Del", "ENST05", "ENST95"],
    ]
    return pd.DataFrame(rows, columns=cols)


class TestNeoantigenMutationId:
    def setup_method(self):
        self.maf = make_maf()
        self.chrom_pos_dict, self.mutation_list, self.mutation_dict = (
            parse_maf_mutations(self.maf)
        )

    def neo_ids(self):
        return {
            row["Variant_Type"]: neoantigen_mutation_id(
                makeID(row), self.mutation_dict, self.chrom_pos_dict
            )
            for _, row in self.maf.iterrows()
        }

    @pytest.mark.parametrize("vtype", ["SNP", "DEL", "INS"])
    def test_every_neoantigen_mutation_id_is_in_mutation_list(self, vtype):
        listed = {m["id"] for m in self.mutation_list}
        for _, row in self.maf[self.maf["Variant_Type"] == vtype].iterrows():
            mid = neoantigen_mutation_id(makeID(row), self.mutation_dict, self.chrom_pos_dict)
            assert mid in listed, f"{vtype} neoantigen mutation_id {mid} not in mutations"

    def test_every_neoantigen_mutation_id_matches_its_clone_mutation(self):
        # PhyloWGS SSM names are the chrom_pos_dict keys (deletions at Start-1).
        names = list(self.chrom_pos_dict)
        mut_data = {"ssms": {f"s{i}": {"name": n} for i, n in enumerate(names)}}
        treefile = {"mut_assignments": {"1": {"ssms": list(mut_data["ssms"])}}}
        clone = set(_collect_clone_mutations(1, treefile, self.chrom_pos_dict, mut_data))
        assert len(clone) == len(self.maf)
        for _, row in self.maf.iterrows():
            mid = neoantigen_mutation_id(makeID(row), self.mutation_dict, self.chrom_pos_dict)
            assert mid in clone, f"{row['Variant_Type']} neoantigen {mid} in no clone"

    def test_deletion_id_uses_maf_start_position(self):
        row = self.maf.iloc[1]
        mid = neoantigen_mutation_id(makeID(row), self.mutation_dict, self.chrom_pos_dict)
        assert mid == "2_2000_AG_D"

    def test_nmd_transcript_is_the_peptide_transcript(self):
        # NMD must describe the transcript generate_mut_fasta builds the
        # peptides on (Transcript_ID), not VEP's Feature.
        for _, row in self.maf.iterrows():
            key = self.mutation_dict[makeID(row)]
            assert self.chrom_pos_dict[key]["transcript"] == row["Transcript_ID"]

    def test_nmd_lookup_key_is_unchanged(self):
        # determine_NMD reads chrom/pos from the mutation_dict value; keep it.
        row = self.maf.iloc[1]
        assert self.mutation_dict[makeID(row)] == "2_1999_AG_D"


class TestMainNeoantigenMutationId:
    """Run ``main()`` end to end so the call site that fills ``mutation_id`` is
    covered, not only the helper. An in-frame deletion avoids the NMD path."""

    MAF_ROWS = [
        # Hugo_Symbol, Chromosome, Start_Position, Ref, Alt, Variant_Type, Classification
        ("GENE1", "1", 1000, "C", "T", "SNP", "Missense_Mutation"),
        ("GENE5", "5", 5000, "CAG", "-", "DEL", "In_Frame_Del"),
    ]

    def _write_inputs(self, tmp_path):
        import argparse
        import json

        cols = ["Hugo_Symbol", "Chromosome", "Start_Position", "Reference_Allele",
                "Tumor_Seq_Allele2", "Variant_Type", "Variant_Classification", "Feature",
                "Transcript_ID"]
        maf = pd.DataFrame([r + ("ENST0", "ENST0") for r in self.MAF_ROWS], columns=cols)
        maf.to_csv(tmp_path / "in.maf", sep="\t", index=False)

        # PhyloWGS names deletions at Start_Position - 1 (chrom_pos_dict keys).
        chrom_pos_dict, _, _ = parse_maf_mutations(maf)
        names = list(chrom_pos_dict)
        ssms = {f"s{i}": {"name": n} for i, n in enumerate(names)}
        (tmp_path / "muts.json").write_text(json.dumps({"ssms": ssms}))
        (tmp_path / "summ.json").write_text(json.dumps({"trees": {"0": {
            "llh": -1.0,
            "structure": {"0": [1]},
            "populations": {"0": {"cellular_prevalence": [1.0]},
                            "1": {"cellular_prevalence": [0.6]}},
        }}}))
        (tmp_path / "trees").mkdir()
        (tmp_path / "trees" / "0.json").write_text(json.dumps({"mut_assignments": {
            "0": {"ssms": []}, "1": {"ssms": list(ssms)}}}))
        (tmp_path / "hla.txt").write_text("x\thla_a_02_01_01\thla_a_02_01_01\n")

        mut_rows, wt_rows = [], []
        for _, row in maf.iterrows():
            base = makeID(row)[:-2]
            mut_rows.append({"Identity": base + "_M", "peptide": "SIINFEKLL",
                             "MHC": "HLA-A*02:01", "pos": 0, "affinity": 50.0})
            wt_rows.append({"Identity": base + "_W", "peptide": "SIINFEKLA",
                            "MHC": "HLA-A*02:01", "pos": 0, "affinity": 900.0})
        pd.DataFrame(mut_rows).to_csv(tmp_path / "mut.tsv", sep="\t", index=False)
        pd.DataFrame(wt_rows).to_csv(tmp_path / "wt.tsv", sep="\t", index=False)

        return argparse.Namespace(
            maf_file=str(tmp_path / "in.maf"), bedpe_file=None,
            summary_file=str(tmp_path / "summ.json"),
            mutation_file=str(tmp_path / "muts.json"), tree_directory="trees",
            release="75", gtf_file=None, cdna_file=None, id="t", patient_id="p",
            cohort="c", HLA_genes=str(tmp_path / "hla.txt"),
            netMHCpan_MUT_input=str(tmp_path / "mut.tsv"),
            netMHCpan_WT_input=str(tmp_path / "wt.tsv"),
            patient_data_file=None, kD_cutoff=500, top_n_trees=1,
        )

    def test_main_reports_unresolved_nmd_total(self, tmp_path, monkeypatch, capsys):
        import neoantigen_utils.generate_input as gi

        args = self._write_inputs(tmp_path)
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(gi, "ensembl_load", lambda *a, **k: None)
        gi.NMD_UNRESOLVED.clear()
        gi.main(args)
        assert "NMD unresolved: 0" in capsys.readouterr().out

    def test_main_deletion_neoantigen_joins_mutations_and_clone(self, tmp_path, monkeypatch):
        import json

        import neoantigen_utils.generate_input as gi

        args = self._write_inputs(tmp_path)
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(gi, "ensembl_load", lambda *a, **k: None)
        gi.main(args)

        out = json.loads((tmp_path / "p_t_input.json").read_text())
        neo_ids = {n["mutation_id"] for n in out["neoantigens"]}
        listed = {m["id"] for m in out["mutations"]}
        clone_ids = set()
        for tree in out["sample_trees"]:
            stack = [tree["topology"]]
            while stack:
                node = stack.pop()
                clone_ids.update(node.get("clone_mutations", []))
                stack.extend(node.get("children", []))

        assert "5_5000_CAG_D" in neo_ids, f"deletion neoantigen missing: {neo_ids}"
        assert neo_ids <= listed, f"orphan mutation_id(s): {neo_ids - listed}"
        assert neo_ids <= clone_ids, f"in no clone: {neo_ids - clone_ids}"
