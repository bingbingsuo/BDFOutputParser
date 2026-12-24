"""pending#44 双向测试：SOCME/SOC-SI 表解析 + spinflip 双 $TDDFT 模块 isf 标注。

- 真跑 fixture: W1 EX-TADF-1 H2CO TADF SOC spin-flip B3LYP/3-21G log
  (tests/fixtures/extadf1_h2co_tadf_soc_spinflip_b3lyp_3_21g.log)，
  含 isf=0 / isf=1 两个 $tddft 模块 + isoc=2 SOC-SI 81 态表。
- 合成 fixture: tests/fixtures/socme_matsoc_isoc3.out，按
  tddft_soc_subs.F90 tddft_soc_matsoc / tddft_soc_matsoc_single 的
  write 格式逐字构造（仓库内暂无 isoc=3 真跑 log）。
"""

from pathlib import Path

import pytest

from bdf_output_parser import BDFOutputParser, MarkdownReporter
from bdf_output_parser.models import BDFParseResult

FIXTURES = Path(__file__).parent / "fixtures"
W1_LOG = FIXTURES / "extadf1_h2co_tadf_soc_spinflip_b3lyp_3_21g.log"
SOCME_ISOC3 = FIXTURES / "socme_matsoc_isoc3.out"
SOLVENT_SOC = FIXTURES / "solvent_soc_si.out"


@pytest.fixture(scope="module")
def w1_result() -> BDFParseResult:
    return BDFOutputParser().parse_file(W1_LOG)


@pytest.fixture(scope="module")
def socme_result() -> BDFParseResult:
    return BDFOutputParser().parse_file(SOCME_ISOC3)


# ===========================================================================
# ② spinflip 双 $TDDFT 模块 isf 头部读取（旧 bug：两模块均被读成 isf=1，
#    单重态根 3.8727 eV 被标 T2）
# ===========================================================================


class TestSpinFlipIsfLabelling:
    def test_two_modules_have_distinct_isf(self, w1_result):
        spin_free = [b for b in w1_result.tddft_blocks if b.spectrum_type == "spin_free"]
        assert len(spin_free) == 2
        assert spin_free[0].isf == 0, "isf=0 模块被误读成 isf=1"
        assert spin_free[1].isf == 1

    def test_singlet_root_labeled_s1(self, w1_result):
        """3.8727 eV（isf=0 模块最低根）应标 S1，而不是 T2。"""
        hits = [
            s for b in w1_result.tddft_blocks if b.spectrum_type == "spin_free"
            for s in b.states
            if s.energy_ev == pytest.approx(3.8727, abs=1e-6)
        ]
        assert hits, "3.8727 eV 根未解析出"
        labels = {s.label for s in hits}
        assert "S1" in labels
        assert not any(l.startswith("T") for l in labels), \
            f"单重态根被标进 T 系: {labels}"

    def test_triplet_lowest_labeled_t1(self, w1_result):
        """isf=1 模块最低根 3.0694 eV 应标 T1。"""
        hits = [
            s for b in w1_result.tddft_blocks if b.spectrum_type == "spin_free"
            for s in b.states
            if s.energy_ev == pytest.approx(3.0694, abs=1e-6)
        ]
        assert hits
        assert all(s.label.startswith("T") for s in hits)
        assert any(s.label == "T1" for s in hits)

    def test_labels_globally_sorted_within_each_isf(self, w1_result):
        singlets, triplets = [], []
        for b in w1_result.tddft_blocks:
            if b.spectrum_type != "spin_free":
                continue
            (singlets if b.isf in (0, None) else triplets).extend(b.states)
        assert [s.label for s in sorted(singlets, key=lambda s: s.energy_ev)] == \
            [f"S{i}" for i in range(1, len(singlets) + 1)]
        assert [s.label for s in sorted(triplets, key=lambda s: s.energy_ev)] == \
            [f"T{i}" for i in range(1, len(triplets) + 1)]


# ===========================================================================
# ① SOC-SI 81 态表结构化字段（真实 W1 产物 + 既有 solvent fixture）
# ===========================================================================


class TestSOCSITableEnrichment:
    def test_soc_block_counts_and_header(self, w1_result):
        soc_blocks = [b for b in w1_result.tddft_blocks if b.spectrum_type == "soc_si"]
        assert len(soc_blocks) == 1
        blk = soc_blocks[0]
        assert len(blk.states) == 81
        assert blk.isoc == 2
        assert blk.nfiles == 2

    def test_ground_state_row(self, w1_result):
        root = next(s for s in w1_result.tddft_blocks[2].states if s.index == 1)
        assert root.soc_spin_character == "Gs"
        assert root.energy_ev == pytest.approx(0.0, abs=1e-9)
        assert root.soc_sf_pair_index == 0
        assert root.symmetry == "A1"

    def test_triplet_component_row(self, w1_result):
        blk = w1_result.tddft_blocks[2]
        row = next(s for s in blk.states if s.index == 2)
        assert row.soc_spin_character == "S+"
        assert row.soc_spin_component == 1
        assert row.soc_contribution_percent == pytest.approx(50.0)
        assert row.soc_sf_pair_index == 1
        assert row.symmetry == "A2"
        assert row.soc_esf_ev == pytest.approx(3.0694)
        assert row.soc_de_ev == pytest.approx(-0.0000, abs=1e-9)
        assert row.soc_splitting == pytest.approx(24756.23)

    def test_singlet_so_row(self, w1_result):
        blk = w1_result.tddft_blocks[2]
        row = next(s for s in blk.states if s.index == 5)
        assert row.soc_spin_character == "So"
        assert row.energy_ev == pytest.approx(3.8727)
        assert row.symmetry == "A2"
        assert row.soc_splitting == pytest.approx(31235.64)

    def test_spin_character_census(self, w1_result):
        blk = w1_result.tddft_blocks[2]
        census: dict[str, int] = {}
        for s in blk.states:
            census[s.soc_spin_character] = census.get(s.soc_spin_character, 0) + 1
        assert census == {"Gs": 1, "S+": 60, "So": 20}

    def test_existing_solvent_fixture_still_enriched(self):
        res = BDFOutputParser().parse_file(SOLVENT_SOC)
        blk = next(b for b in res.tddft_blocks if b.spectrum_type == "soc_si")
        assert len(blk.states) == 12
        first = blk.states[0]
        assert first.soc_spin_character == "S+"
        assert first.soc_spin_component == 1
        assert first.soc_contribution_percent == pytest.approx(41.9)
        assert first.soc_sf_pair_index == 1
        assert first.symmetry == "A"
        assert first.soc_esf_ev == pytest.approx(1.4859)
        assert first.soc_de_ev == pytest.approx(-0.0039)


# ===========================================================================
# ① [tddft_soc_matsoc] 显式 SOC 矩阵元表（isoc=3 合成 fixture，逐字按
#    tddft_soc_subs.F90 write 格式构造）
# ===========================================================================


class TestSOCMEMatrixElements:
    def test_isoc3_module_header_from_echo(self, socme_result):
        blocks = [b for b in socme_result.tddft_blocks if b.spectrum_type == "soc_si"]
        assert len(blocks) == 1
        blk = blocks[0]
        assert blk.isoc == 3, "isoc 应从 $tddft 输入回显读出"
        assert blk.states == []

    def test_summary_counts(self, socme_result):
        blk = socme_result.tddft_blocks[0]
        assert blk.soc_me_sf_states == 5
        assert blk.soc_me_sf_pairs == 4

    def test_pairs_and_indices(self, socme_result):
        blk = socme_result.tddft_blocks[0]
        pairs = blk.soc_me_pairs
        assert [p.pair_index for p in pairs] == [1, 2, 3, 4]
        # pair 1: <GS |Hso| file1,irrep1,state1>
        p1 = pairs[0]
        assert (p1.bra_file, p1.bra_irrep, p1.bra_state) == (0, 0, 0)
        assert (p1.ket_file, p1.ket_irrep, p1.ket_state) == (1, 1, 1)
        assert (p1.dim_bra, p1.dim_ket) == (1, 1)
        p3 = pairs[2]
        assert (p3.bra_file, p3.bra_state) == (1, 1)
        assert (p3.ket_file, p3.ket_state) == (2, 1)

    def test_element_values(self, socme_result):
        blk = socme_result.tddft_blocks[0]
        p1 = blk.soc_me_pairs[0]
        assert len(p1.elements) == 1
        e = p1.elements[0]
        assert (e.mi, e.mj) == (0.0, 0.5)
        assert e.re_au == pytest.approx(0.000123)
        assert e.re_cm1 == pytest.approx(0.02699)
        assert e.im_au == pytest.approx(0.0)
        assert e.im_cm1 == pytest.approx(0.0)
        # pair 2 有两个 (mi,mj) 分量，含虚部与非零 Im(cm^-1)
        p2 = blk.soc_me_pairs[1]
        assert len(p2.elements) == 2
        e_neg = p2.elements[1]
        assert (e_neg.mi, e_neg.mj) == (-0.5, 0.5)
        assert e_neg.im_au == pytest.approx(-0.000456)
        assert e_neg.im_cm1 == pytest.approx(-0.1001)
        # pair 3 实部为负
        assert blk.soc_me_pairs[2].elements[0].re_au == pytest.approx(-0.000789)
        assert blk.soc_me_pairs[2].elements[0].re_cm1 == pytest.approx(-0.17318)

    def test_socme_attached_alongside_socsi_table(self):
        """isoc=2 场景：矩阵元表与 SOC-SI 表同块挂载。"""
        content = (SOCME_ISOC3.read_text()
                   + "\n *** List of SOC-SI results ***\n\n"
                   "  No.      ExEnergies            Dominant Excitations"
                   "         Esf        dE      Eex(eV)     (cm^-1) \n\n"
                   "    1      -0.0000 eV   100.0%  Spin: |Gs,1>    0-th   A1"
                   "    0.0000   -0.0000    0.0000         0.00\n")
        res = BDFOutputParser().parse(content)
        blk = next(b for b in res.tddft_blocks if b.spectrum_type == "soc_si")
        assert len(blk.states) == 1
        assert len(blk.soc_me_pairs) == 4
        assert blk.isoc == 3  # 合成片段沿用 isoc=3 的 $tddft 回显


# ===========================================================================
# 双向：parse → model_dump_json → model_validate_json 等值回读
# ===========================================================================


class TestJSONRoundTrip:
    def test_socsi_and_spinfree_blocks_roundtrip(self, w1_result):
        json_str = w1_result.model_dump_json(exclude_none=True)
        reparsed = BDFParseResult.model_validate_json(json_str)
        assert len(reparsed.tddft_blocks) == len(w1_result.tddft_blocks)
        for orig, back in zip(w1_result.tddft_blocks, reparsed.tddft_blocks):
            assert back.spectrum_type == orig.spectrum_type
            assert back.isf == orig.isf
            assert back.isoc == orig.isoc
            assert back.nfiles == orig.nfiles
            assert len(back.states) == len(orig.states)
        soc = next(b for b in reparsed.tddft_blocks if b.spectrum_type == "soc_si")
        row5 = next(s for s in soc.states if s.index == 5)
        assert row5.label == "S1" or row5.soc_spin_character == "So"
        assert row5.soc_splitting == pytest.approx(31235.64)
        assert row5.soc_spin_character == "So"

    def test_socme_pairs_roundtrip(self, socme_result):
        json_str = socme_result.model_dump_json(exclude_none=True)
        reparsed = BDFParseResult.model_validate_json(json_str)
        blk = next(b for b in reparsed.tddft_blocks if b.spectrum_type == "soc_si")
        assert len(blk.soc_me_pairs) == 4
        p1 = blk.soc_me_pairs[0]
        assert p1.pair_index == 1
        assert p1.elements[0].re_au == pytest.approx(0.000123)
        assert p1.ket_state == 1

    def test_markdown_report_renders(self, w1_result, socme_result):
        for res in (w1_result, socme_result):
            md = MarkdownReporter(language="zh").render(res)
            assert "TDDFT" in md
