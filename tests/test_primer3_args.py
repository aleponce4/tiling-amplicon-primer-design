from amplicon_primer_design.config import DesignConfig
from amplicon_primer_design.primer_design import build_primer3_global_args


def test_primer3_global_args_include_thermodynamic_constraints_and_weights():
    config = DesignConfig(fasta="target.fasta")
    args = build_primer3_global_args(
        config=config,
        primer_length=19,
        tm_low=55,
        tm_high=65,
        gc_low=35,
        gc_high=67,
        product_low=850,
        product_high=1150,
        target_product_size=1000,
        tm_diff_delta=0,
    )

    assert args["PRIMER_MAX_SELF_ANY_TH"] == config.max_self_any_th
    assert args["PRIMER_MAX_SELF_END_TH"] == config.max_self_end_th
    assert args["PRIMER_PAIR_MAX_COMPL_ANY_TH"] == config.max_pair_compl_any_th
    assert args["PRIMER_PAIR_MAX_COMPL_END_TH"] == config.max_pair_compl_end_th
    assert args["PRIMER_MAX_HAIRPIN_TH"] == config.max_hairpin_th
    assert args["PRIMER_MAX_END_STABILITY"] == config.max_end_stability
    assert args["PRIMER_WT_SELF_END_TH"] == config.wt_self_end_th
    assert args["PRIMER_PAIR_WT_COMPL_END_TH"] == config.pair_wt_compl_end_th


def test_primer3_global_args_include_product_optimum_weights_and_chemistry():
    config = DesignConfig(fasta="target.fasta")
    args = build_primer3_global_args(
        config=config,
        primer_length=19,
        tm_low=55,
        tm_high=65,
        gc_low=35,
        gc_high=67,
        product_low=850,
        product_high=1150,
        target_product_size=1000,
        tm_diff_delta=2,
    )

    assert args["PRIMER_PRODUCT_OPT_SIZE"] == 1000
    assert args["PRIMER_PAIR_WT_PRODUCT_SIZE_LT"] == config.pair_wt_product_size_lt
    assert args["PRIMER_PAIR_WT_PRODUCT_SIZE_GT"] == config.pair_wt_product_size_gt
    assert args["PRIMER_PAIR_WT_DIFF_TM"] == config.pair_wt_diff_tm
    assert args["PRIMER_WT_GC_PERCENT_LT"] == config.wt_gc_percent_lt
    assert args["PRIMER_WT_TM_GT"] == config.wt_tm_gt
    assert args["PRIMER_PAIR_MAX_DIFF_TM"] == config.max_tm_difference + 2
    assert args["PRIMER_SALT_MONOVALENT"] == config.chemistry.mv_conc
    assert args["PRIMER_SALT_DIVALENT"] == config.chemistry.dv_conc
    assert args["PRIMER_DNTP_CONC"] == config.chemistry.dntp_conc
    assert args["PRIMER_DNA_CONC"] == config.chemistry.dna_conc
