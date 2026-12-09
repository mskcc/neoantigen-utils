"""Unit tests for the NMDetective-B (Lindeboom et al. 2019) implementation in
``generate_input.py``.

The module under test imports several heavy third-party libraries at import
time (Bio, pyensembl, ...). Mirroring the import-stubbing pattern used
elsewhere in this repo, we inject lightweight stubs into ``sys.modules`` for any
dependency that may be absent (notably ``pyensembl``) before loading the module
by file path. The NMD logic we test does not use those libraries directly.
"""

import csv
import importlib.util
import sys
import types
from pathlib import Path

import pytest


# --------------------------------------------------------------------------- #
# Module loading with dependency stubbing
# --------------------------------------------------------------------------- #
def _install_stub(name):
    """Register a bare module (and parent packages) in sys.modules if missing."""
    if name in sys.modules:
        return
    parts = name.split(".")
    for i in range(1, len(parts) + 1):
        sub = ".".join(parts[:i])
        if sub not in sys.modules:
            sys.modules[sub] = types.ModuleType(sub)


def _load_generate_input():
    # pyensembl is not required for the pure NMD logic; stub it unconditionally
    # so the module imports on hosts without pyensembl / a GRCh37 cache.
    for mod in ("pyensembl", "pyensembl.genome"):
        _install_stub(mod)
    if not hasattr(sys.modules["pyensembl"], "EnsemblRelease"):
        sys.modules["pyensembl"].EnsemblRelease = object
    if not hasattr(sys.modules["pyensembl.genome"], "Genome"):
        sys.modules["pyensembl.genome"].Genome = object

    # Bio / numpy are usually present, but stub Bio pieces defensively.
    try:
        import Bio  # noqa: F401
        import Bio.pairwise2  # noqa: F401
    except Exception:
        _install_stub("Bio")
        _install_stub("Bio.pairwise2")
        sys.modules["Bio.pairwise2"].pairwise2 = types.SimpleNamespace()
        sys.modules["Bio.pairwise2"].format_alignment = lambda *a, **k: ""
        sys.modules["Bio"].pairwise2 = sys.modules["Bio.pairwise2"]

    here = Path(__file__).resolve().parent
    script = (
        here.parent / "src" / "neoantigen_utils" / "generate_input.py"
    )
    spec = importlib.util.spec_from_file_location("generate_input", script)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


gi = _load_generate_input()


FIXTURE = Path(__file__).resolve().parent / "nmd_table2_fixture.csv"

# Map the fixture's label vocabulary onto the module's exact return strings.
LABEL_MAP = {
    "Last exon": "Last Exon",
    "Start-proximal": "Start-proximal",
    "Long exon": "Long Exon",
    "50nt Rule": "50nt Rule",
    "Trigger NMD": "Trigger NMD",
}


def _load_fixture_rows():
    with open(FIXTURE, newline="") as fh:
        return list(csv.DictReader(fh))


# --------------------------------------------------------------------------- #
# 1. Ground-truth table (paper Suppl. Table 2) drives the pure classifier
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("row", _load_fixture_rows(), ids=lambda r: f"{r['gene']}_{r['pos']}")
def test_classify_nmd_matches_paper_table2(row):
    is_last_exon = row["lastExon"].strip().lower() == "true"
    dist_from_start = int(row["distToStart"])
    exon_len = int(row["exonLength"])
    within_50 = row["rule50bp"].strip().lower() == "true"

    expected = LABEL_MAP[row["expected_nmd"].strip()]
    result = gi.classify_nmd(is_last_exon, dist_from_start, exon_len, within_50)
    assert result == expected


def test_fixture_covers_both_strands_and_two_labels():
    rows = _load_fixture_rows()
    strands = {r["strand"] for r in rows}
    labels = {r["expected_nmd"].strip() for r in rows}
    assert strands == {"+", "-"}
    assert labels == {"Last exon", "Start-proximal"}
    assert len(rows) == 23


# --------------------------------------------------------------------------- #
# 2a. Pure decision-tree branch coverage (branches the table lacks)
# --------------------------------------------------------------------------- #
def test_classify_last_exon_wins_over_everything():
    # Even with a near-start, short, penultimate PTC, last-exon takes priority.
    assert gi.classify_nmd(True, 10, 100, True) == "Last Exon"


def test_classify_start_proximal_boundary():
    assert gi.classify_nmd(False, 149, 1000, False) == "Start-proximal"
    # exactly 150 is NOT start-proximal
    assert gi.classify_nmd(False, 150, 1000, False) == "Long Exon"


def test_classify_long_exon():
    assert gi.classify_nmd(False, 300, 408, False) == "Long Exon"
    # 407 is not "long" (must be > 407)
    assert gi.classify_nmd(False, 300, 407, False) == "Trigger NMD"


def test_classify_50nt_rule():
    assert gi.classify_nmd(False, 300, 200, True) == "50nt Rule"


def test_classify_trigger_nmd():
    assert gi.classify_nmd(False, 300, 200, False) == "Trigger NMD"


# --------------------------------------------------------------------------- #
# 2b. Feature-extraction / end-to-end coverage on hand-built transcripts.
#     Each test targets a specific confirmed bug and would FAIL under the old
#     genomic-coordinate logic.
# --------------------------------------------------------------------------- #
def _features(exons, strand, mut_pos, mut_to_stop_dist, start_codon_offset=0):
    """Features for a PTC ``mut_to_stop_dist`` nt downstream of ``mut_pos``."""
    mut_offset = gi._spliced_offset(exons, strand, mut_pos)
    if mut_offset is None:
        return None
    return gi.nmd_features_at_ptc(
        exons, mut_offset + mut_to_stop_dist, start_codon_offset
    )


def _classify_from_exons(exons, strand, mut_pos, mut_to_stop_dist, start_codon_offset=0):
    feats = _features(exons, strand, mut_pos, mut_to_stop_dist, start_codon_offset)
    return feats, gi.classify_nmd(**feats)


def test_bug6_exon_length_off_by_one():
    # Inclusive genomic range 100..200 is 101 nt, not 100.
    assert gi._exon_len((100, 200)) == 101


def test_bug1_far_ptc_is_not_start_proximal_plus_strand():
    # Plus strand, 3 short exons of 100 nt each (offsets 0..99, 100..199, 200..299).
    # Mutation early in exon 1, PTC 220 nt downstream lands in exon 3 (the last
    # exon here) -> to isolate bug #1 we add a 4th exon so exon 3 is internal.
    exons = [(1000, 1099), (2000, 2099), (3000, 3099), (4000, 4099)]  # 4x100nt
    # mutation at spliced offset 10 (exon1). PTC 210 nt downstream => offset 220
    # => exon index 2 (third exon), internal, dist_from_start=220 (>150),
    # exon len 100 (<=407), not penultimate-within-50 => Trigger NMD.
    feats, label = _classify_from_exons(exons, "+", 1010, 210)
    assert feats["is_last_exon"] is False
    assert feats["dist_from_start_nt"] == 220
    assert label == "Trigger NMD"  # old sign-inverted logic returned Start-proximal


def test_bug5_minus_strand_spliced_offset():
    # Minus strand: transcript 5' end is the HIGH genomic coordinate.
    # exons ordered 5'->3': (2000,2099) then (1000,1099).
    exons = [(2000, 2099), (1000, 1099)]
    # genomic pos 2090 is 9 nt into the transcript (2099 -> offset0 ... 2090 -> offset9)
    assert gi._spliced_offset(exons, "-", 2090) == 9
    # genomic pos 1099 is start of exon2 => offset 100
    assert gi._spliced_offset(exons, "-", 1099) == 100
    # A plus-strand reading of the same coords would be wrong:
    assert gi._spliced_offset(exons, "+", 2090) == 90


def test_bug4_own_exon_ptc_anchored_to_mutation_not_exon_start():
    # Single large exon; PTC stays in the mutation's own exon and its distance
    # from the start codon must be measured from the mutation position + offset,
    # NOT from the exon start.
    exons = [(1000, 2000)]  # 1001 nt, last & only exon
    feats = _features(exons, "+", 1500, 30, start_codon_offset=0)
    # mutation spliced offset = 500; PTC offset = 530; dist_from_start = 530.
    assert feats["dist_from_start_nt"] == 530
    assert feats["is_last_exon"] is True


def test_bug3_same_exon_by_index_not_length_equality():
    # Two exons of EQUAL length (100 nt). Mutation in exon 1; a short PTC must
    # stay in exon 1, decided by index, not by matching exon lengths.
    exons = [(1000, 1099), (5000, 5099)]  # both 100 nt
    feats = _features(exons, "+", 1010, 20)  # PTC at offset 30
    # PTC is in exon index 0 (the last is index1) -> not last exon.
    assert feats["is_last_exon"] is False
    # exon length reported is exon 0's length (100), unambiguous.
    assert feats["ptc_exon_len_nt"] == 100


def test_bug2_50nt_rule_measures_distance_to_final_junction():
    # 3 exons; PTC lands in the penultimate exon within 50 nt of its 3' end
    # (the final exon-exon junction). Old code measured from the 5' start.
    # Exon layout (plus strand), spliced offsets:
    #   exon0: 0..99   (100 nt)
    #   exon1: 100..699 (600 nt)  <- penultimate; 3' end at offset 699
    #   exon2: 700..799 (100 nt)  <- last
    exons = [(1000, 1099), (2000, 2599), (3000, 3099)]
    # Put PTC at spliced offset 680 => 19 nt upstream of junction (offset 699).
    # mutation at offset 100 (start of exon1), PTC 580 downstream => 680.
    feats = _features(exons, "+", 2000, 580)
    assert feats["is_last_exon"] is False
    assert feats["within_50nt_of_last_junction"] is True
    # But penultimate exon is 600 nt (>407): Long Exon wins per tree order.
    assert gi.classify_nmd(**feats) == "Long Exon"

    # Now a SHORT penultimate exon so the 50nt branch is actually reached.
    exons2 = [(1000, 1099), (2000, 2199), (3000, 3099)]  # penult = 200 nt
    # penult offsets 100..299, junction at 299. PTC at 280 => 19 nt upstream.
    feats2 = _features(exons2, "+", 2000, 180)
    assert feats2["within_50nt_of_last_junction"] is True
    assert gi.classify_nmd(**feats2) == "50nt Rule"


def test_end_to_end_long_exon_branch():
    # PTC well past the start, in a long (>407) internal exon.
    exons = [(1000, 1099), (2000, 2999), (3000, 3099)]  # middle exon 1000 nt
    feats = _features(exons, "+", 2010, 200)  # PTC offset ~ 110+200
    assert feats["ptc_exon_len_nt"] == 1000
    assert feats["is_last_exon"] is False
    assert gi.classify_nmd(**feats) == "Long Exon"


# --------------------------------------------------------------------------- #
# 3. Robustness: unlocalizable PTC -> "False", no exception.
# --------------------------------------------------------------------------- #
def test_extract_features_returns_none_for_intronic_mutation():
    exons = [(1000, 1099), (2000, 2099)]
    # genomic pos 1500 is in the intron between the two exons.
    assert _features(exons, "+", 1500, 30) is None


# --------------------------------------------------------------------------- #
# 3b. determine_NMD finds the PTC by translating the mutant transcript.
#     Hand-built transcripts. The filler codon GCC has no stop in any frame
#     (GCC / CCG / CGC), so the only stops are the ones placed on purpose.
# --------------------------------------------------------------------------- #
FILLER = "GCC"
COMP = str.maketrans("ACGT", "TGCA")


def _rc(seq):
    return seq.translate(COMP)[::-1]


def _cds(n_codons, motifs, wt_stop_codon):
    """ATG + filler codons, with ``motifs`` ({codon_index: seq}) written in and
    the WT stop (TAA) at codon ``wt_stop_codon``."""
    codons = ["ATG"] + [FILLER] * (n_codons - 1)
    seq = "".join(codons)
    for idx, motif in motifs.items():
        seq = seq[: idx * 3] + motif + seq[idx * 3 + len(motif):]
    seq = seq[: wt_stop_codon * 3] + "TAA" + seq[wt_stop_codon * 3 + 3:]
    return seq


def _stub_ensembl(exons, strand, cdna, start_offset=0):
    Exon = lambda s, e: types.SimpleNamespace(start=s, end=e)
    transcript = types.SimpleNamespace(
        strand=strand,
        exons=[Exon(s, e) for s, e in exons],
        sequence=cdna,
        start_codon_spliced_offsets=[start_offset, start_offset + 1, start_offset + 2],
    )

    class _Ensembl:
        def transcript_by_id(self, tid):
            return transcript

    return _Ensembl()


# Three exons, 300 / 300 / 600 nt = 1,200 nt of cDNA. Start codon at offset 0,
# WT stop at codon 333 (offset 999, in the last exon).
EXONS_PLUS = [(1000, 1299), (2000, 2299), (3000, 3599)]
EXONS_MINUS = [(9000, 9299), (8000, 8299), (7000, 7599)]  # 5'->3', high -> low

# "CTAAGC" in frame 0 is CTA AGC (no stop); one frame over it reads TAA at the
# motif offset + 1. Written at codon 70, that TAA sits at WT offset 211.
CDNA_FS1 = _cds(400, {70: "CTAAGC"}, 333)


def test_frameshift_ptc_is_the_mutant_stop_not_the_wt_stop():
    # 1-nt deletion of the G at spliced offset 150 (genomic 1150); MAF-style
    # pos is the base before the deletion. The mutant reads WT frame +1 and
    # meets TAA at WT offset 211, in exon 0, long before the WT stop (999).
    assert CDNA_FS1[150] == "G"
    ptc = gi.frameshift_ptc_offset(
        CDNA_FS1, EXONS_PLUS, "+", 0, pos=1149, inserted="", deleted="G"
    )
    assert ptc == 211
    # The WT-window proxy put this PTC at the WT stop (last exon) -> "Last Exon".
    ens = _stub_ensembl(EXONS_PLUS, "+", CDNA_FS1)
    assert gi.determine_NMD("1", 1149, "", "G", ens, transcriptID="ENST1") == "Trigger NMD"


def test_frameshift_ptc_minus_strand_multibase_deletion():
    # Same cDNA on the minus strand. Delete cDNA offsets 150..153 ("GCCG").
    # Those are genomic 9149..9146, whose + strand sequence is rc("GCCG").
    # A 4-nt deletion also shifts to frame +1, so the same TAA (WT 211) is hit.
    assert CDNA_FS1[150:154] == "GCCG"
    deleted_plus = _rc("GCCG")
    assert deleted_plus != "GCCG"  # orientation actually matters here
    ptc = gi.frameshift_ptc_offset(
        CDNA_FS1, EXONS_MINUS, "-", 0, pos=9145, inserted="", deleted=deleted_plus
    )
    assert ptc == 211
    ens = _stub_ensembl(EXONS_MINUS, "-", CDNA_FS1)
    assert gi.determine_NMD("1", 9145, "", deleted_plus, ens, "ENST1") == "Trigger NMD"


def test_frameshift_ptc_insertion_in_last_exon():
    # 1-nt insertion between cDNA offsets 698 and 699 (genomic 3098 | 3099).
    # The mutant then reads WT frame +2; "GCTAAG" at codon 250 has TAA at
    # WT offset 752, in the last exon.
    cdna = _cds(400, {250: "GCTAAG"}, 333)
    ptc = gi.frameshift_ptc_offset(
        cdna, EXONS_PLUS, "+", 0, pos=3098, inserted="A", deleted=""
    )
    assert ptc == 752
    ens = _stub_ensembl(EXONS_PLUS, "+", cdna)
    assert gi.determine_NMD("1", 3098, "A", "", ens, "ENST1") == "Last Exon"


def test_frameshift_ptc_minus_strand_insertion():
    # Insertion between cDNA offsets 698 and 699 on the minus strand: exon 2
    # (7599 -> 7000) starts at offset 600, so offsets 698/699 are genomic
    # 7501/7500 and MAF pos (the lower flank) is 7500. Inserted + strand "T"
    # is "A" in the transcript.
    cdna = _cds(400, {250: "GCTAAG"}, 333)
    ptc = gi.frameshift_ptc_offset(
        cdna, EXONS_MINUS, "-", 0, pos=7500, inserted="T", deleted=""
    )
    assert ptc == 752


def test_stop_created_inside_the_inserted_bases():
    # Insert "TAAG" at a codon boundary (between offsets 149 and 150): the
    # first mutant codon at 150 is TAA itself. The PTC maps to the insertion site.
    ptc = gi.frameshift_ptc_offset(
        CDNA_FS1, EXONS_PLUS, "+", 0, pos=1149, inserted="TAAG", deleted=""
    )
    assert ptc == 150


def test_stop_inside_insertion_minus_strand_needs_revcomp():
    # Minus strand, insertion between cDNA offsets 149 | 150 (genomic 9150 |
    # 9149, MAF pos = 9149). + strand "CTTA" is "TAAG" in the transcript, so the
    # first mutant codon at 150 is TAA; read without reverse-complementing,
    # "CTTA" gives no stop there.
    ptc = gi.frameshift_ptc_offset(
        CDNA_FS1, EXONS_MINUS, "-", 0, pos=9149, inserted="CTTA", deleted=""
    )
    assert ptc == 150


def test_no_stop_before_transcript_end_is_its_own_class():
    # No motif: frame +1 of GCC filler, of "GCC TAA GCC" around the WT stop and
    # of the GCC 3' UTR never reads a stop -> the mutant runs off the end.
    cdna = _cds(400, {}, 333)
    assert gi.frameshift_ptc_offset(
        cdna, EXONS_PLUS, "+", 0, pos=1149, inserted="", deleted="G"
    ) is None
    ens = _stub_ensembl(EXONS_PLUS, "+", cdna)
    assert gi.determine_NMD("1", 1149, "", "G", ens, "ENST1") == "No PTC"


@pytest.mark.parametrize(
    "pos, inserted, deleted, why",
    [
        (1149, "", "A", "reference base is G, not A"),
        (1298, "", "GC", "deletion runs past the exon end into the intron"),
        (1299, "A", "", "insertion flanked by an intronic base"),
        (1500, "", "G", "intronic"),
    ],
)
def test_unplaceable_variant_is_sentinel_false(pos, inserted, deleted, why):
    with pytest.raises(gi.NMDUnresolvable):
        gi.frameshift_ptc_offset(
            CDNA_FS1, EXONS_PLUS, "+", 0, pos=pos, inserted=inserted, deleted=deleted
        )
    ens = _stub_ensembl(EXONS_PLUS, "+", CDNA_FS1)
    assert gi.determine_NMD("1", pos, inserted, deleted, ens, "ENST1") == "False", why


def test_cdna_length_must_match_exons():
    ens = _stub_ensembl(EXONS_PLUS, "+", CDNA_FS1[:-1])
    assert gi.determine_NMD("1", 1149, "", "G", ens, "ENST1") == "False"


def test_transcript_without_start_codon_is_sentinel_false():
    ens = _stub_ensembl(EXONS_PLUS, "+", CDNA_FS1)
    ens.transcript_by_id("x").start_codon_spliced_offsets = []
    assert gi.determine_NMD("1", 1149, "", "G", ens, "ENST1") == "False"


def test_variant_downstream_of_wt_stop_is_sentinel_false():
    # cDNA offset 1098 (genomic 3498) is 3' UTR (WT stop at 999): the mutant
    # still stops at the WT stop, upstream of the variant, so no PTC is caused.
    assert CDNA_FS1[1098] == "G"
    with pytest.raises(gi.NMDUnresolvable):
        gi.frameshift_ptc_offset(
            CDNA_FS1, EXONS_PLUS, "+", 0, pos=3497, inserted="", deleted="G"
        )


def test_determine_nmd_returns_false_when_transcript_unresolvable():
    class _Ensembl:
        def transcript_by_id(self, tid):
            raise ValueError("no such transcript")

    assert gi.determine_NMD("1", 1149, "", "G", _Ensembl(), "ENST0000FAKE.1") == "False"


# --------------------------------------------------------------------------- #
# 4. Optional integration test: only runs if pyensembl + a GRCh37 cache exist.
# --------------------------------------------------------------------------- #
def test_optional_pyensembl_integration():
    pytest.importorskip("pyensembl", reason="pyensembl not installed")
    try:
        from pyensembl import EnsemblRelease
        ensembl = EnsemblRelease(75)  # GRCh37
        # Trigger a lookup; if the cache is missing this raises.
        ensembl.transcript_by_id("ENST00000218516")
    except Exception as exc:  # noqa: BLE001
        pytest.skip(f"GRCh37 pyensembl cache unavailable: {exc}")

    rows = _load_fixture_rows()
    checked = 0
    for row in rows[:3]:
        tid = row["transcript"].split(".")[0]
        try:
            t = ensembl.transcript_by_id(tid)
        except Exception:
            continue
        transcript = gi._resolve_transcript(
            row["chr"].replace("chr", ""), int(row["pos"]), ensembl, tid
        )
        assert transcript.strand == row["strand"]
        checked += 1
    if checked == 0:
        pytest.skip("no fixture transcripts resolvable in this cache")


# --------------------------------------------------------------------------- #
# 5. Indels at or upstream of the start codon, and the unresolved tally.
# --------------------------------------------------------------------------- #
# 30-nt 5' UTR of GCC filler, then the CDS of CDNA_FS1 (start codon at 30).
CDNA_UTR5 = FILLER * 10 + CDNA_FS1[:1170]


@pytest.mark.parametrize(
    "pos, deleted, where",
    [
        (1009, "C", "5' UTR"),       # cDNA offset 10
        (1029, "A", "the ATG itself"),  # cDNA offset 30
    ],
)
def test_indel_at_or_upstream_of_start_codon_is_unresolvable(pos, deleted, where):
    # The mutant ATG moves, so scanning from the WT start offset would read the
    # wrong frame and find a plausible-looking stop.
    assert CDNA_UTR5[pos - 1000 + 1] == deleted
    with pytest.raises(gi.NMDUnresolvable):
        gi.frameshift_ptc_offset(
            CDNA_UTR5, EXONS_PLUS, "+", 30, pos=pos, inserted="", deleted=deleted
        )
    ens = _stub_ensembl(EXONS_PLUS, "+", CDNA_UTR5, start_offset=30)
    assert gi.determine_NMD("1", pos, "", deleted, ens, "ENST1") == "False", where


def test_deletion_just_after_start_codon_is_still_placed():
    # Delete the first base after the ATG (offset 33): the start codon is
    # intact, the mutant reads frame +1 and meets the motif's TAA, which sits
    # 30 nt later than in CDNA_FS1 (211 + 30).
    assert CDNA_UTR5[33] == "G"
    ptc = gi.frameshift_ptc_offset(
        CDNA_UTR5, EXONS_PLUS, "+", 30, pos=1032, inserted="", deleted="G"
    )
    assert ptc == 241


def test_unresolved_nmd_is_counted_by_reason(capsys):
    gi.NMD_UNRESOLVED.clear()
    ens = _stub_ensembl(EXONS_PLUS, "+", CDNA_FS1)
    gi.determine_NMD("1", 1149, "", "A", ens, "ENST1")  # reference mismatch
    gi.determine_NMD("1", 1149, "", "A", ens, "ENST1")

    class _Broken:
        def transcript_by_id(self, tid):
            raise TypeError("api changed")

    gi.determine_NMD("1", 1149, "", "G", _Broken(), "ENST1")
    assert gi.NMD_UNRESOLVED == {
        "deleted bases do not match the transcript": 2,
        "unexpected TypeError": 1,
    }
    capsys.readouterr()
    gi.report_nmd_unresolved()
    out = capsys.readouterr().out
    assert "NMD unresolved: 3" in out
    assert "unexpected TypeError: 1" in out
    gi.NMD_UNRESOLVED.clear()
