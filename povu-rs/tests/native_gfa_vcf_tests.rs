use povu::{
    detect_flubble_stack, gfa_to_vcf, gfa_to_vcf_document, Error, FlubbleCandidate, NativeGfa,
};
use std::fs;
use std::path::{Path, PathBuf};

fn fixture_path(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .expect("povu-rs has a repository parent")
        .join("tests/lean4_conformance/fixtures")
        .join(name)
}

fn native_record_lines(fixture: &str, reference: &str) -> Vec<String> {
    let temp = tempfile::tempdir().expect("tempdir");
    let ref_file = temp.path().join("refs.txt");
    fs::write(&ref_file, format!("{reference}\n")).expect("write reference file");
    let document = gfa_to_vcf_document(fixture_path(fixture), Some(&ref_file)).expect("native VCF");
    document
        .to_vcf_string()
        .expect("serialize VCF")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect()
}

fn native_record_lines_from_text(gfa: &str, reference: &str) -> Vec<String> {
    let temp = tempfile::tempdir().expect("tempdir");
    let gfa_path = temp.path().join("input.gfa");
    let ref_file = temp.path().join("refs.txt");
    fs::write(&gfa_path, gfa).expect("write GFA");
    fs::write(&ref_file, format!("{reference}\n")).expect("write reference file");
    let document = gfa_to_vcf_document(&gfa_path, Some(&ref_file)).expect("native VCF");
    document
        .to_vcf_string()
        .expect("serialize VCF")
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(str::to_string)
        .collect()
}

#[test]
fn flubble_stack_port_matches_lean_close_after_gap_rule() {
    let stack = vec![
        FlubbleCandidate { id: 1, class_id: 1 },
        FlubbleCandidate { id: 2, class_id: 2 },
        FlubbleCandidate { id: 3, class_id: 1 },
        FlubbleCandidate { id: 4, class_id: 2 },
    ];
    let boundaries = detect_flubble_stack(&stack);
    assert_eq!(boundaries.len(), 2);
    assert_eq!(boundaries[0].open_edge, 1);
    assert_eq!(boundaries[0].close_edge, 3);
    assert_eq!(boundaries[1].open_edge, 2);
    assert_eq!(boundaries[1].close_edge, 4);

    let immediate_same = vec![
        FlubbleCandidate {
            id: 10,
            class_id: 7,
        },
        FlubbleCandidate {
            id: 11,
            class_id: 7,
        },
        FlubbleCandidate {
            id: 12,
            class_id: 7,
        },
    ];
    assert!(detect_flubble_stack(&immediate_same).is_empty());
}

#[test]
fn native_gfa_to_vcf_matches_lean_minimal_substitution_fixture() {
    assert_eq!(
        native_record_lines("minimal_substitution.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t2\t>0>3\tC\tG\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>1,>2;VARTYPE=SUB;TANGLED=F;ES=>0>3;LV=0\tGT\t0\t1"
        ]
    );
}

#[test]
fn native_gfa_to_vcf_parses_w_lines_with_same_path_model() {
    let gfa = "\
H\tVN:Z:1.1
S\t0\tA
S\t1\tC
S\t2\tG
S\t3\tT
L\t0\t+\t1\t+\t0M
L\t1\t+\t3\t+\t0M
L\t0\t+\t2\t+\t0M
L\t2\t+\t3\t+\t0M
W\tHG1\t1\tchr1\t0\t3\t>0>1>3
W\tHG2\t1\tchr1\t0\t3\t>0>2>3
";
    assert_eq!(
        native_record_lines_from_text(gfa, "HG1"),
        vec![
            "HG1#1#chr1:0-3\t2\t>0>3\tC\tG\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>1,>2;VARTYPE=SUB;TANGLED=F;ES=>0>3;LV=0\tGT\t0\t1"
        ]
    );
}

#[test]
fn native_gfa_to_vcf_anchors_mixed_sites_like_vg_deconstruct() {
    // HG2 has a SNV (C>G) and HG3 a deletion of the same base: one record, every allele anchored on the
    // last base of the start node (T), as vg deconstruct writes it
    let gfa = "\
H\tVN:Z:1.1
S\t0\tAT
S\t1\tC
S\t2\tG
S\t3\tA
L\t0\t+\t1\t+\t0M
L\t1\t+\t3\t+\t0M
L\t0\t+\t2\t+\t0M
L\t2\t+\t3\t+\t0M
L\t0\t+\t3\t+\t0M
W\tHG1\t1\tchr1\t0\t4\t>0>1>3
W\tHG2\t1\tchr1\t0\t4\t>0>2>3
W\tHG3\t1\tchr1\t0\t3\t>0>3
";
    assert_eq!(
        native_record_lines_from_text(gfa, "HG1"),
        vec![
            "HG1#1#chr1:0-4\t2\t>0>3\tTC\tTG,T\t60\tPASS\tAC=1,1;AF=0.3333333333333333,0.3333333333333333;AN=3;NS=3;AT=>0>1,>0>2,>0;VARTYPE=SUB;TANGLED=F;ES=>0>3;LV=0\tGT\t0\t1\t2"
        ]
    );
}

#[test]
fn native_gfa_to_vcf_suffixes_repeated_bubble_ids() {
    // HG1 passes the bubble >0>3 twice, 10 kb apart: one record per pass, IDs >0>3 and >0>3_2, each walk
    // assigned to the pass with the closest context (HG2 differs at the first pass only, HG3 at the second only)
    let gfa = format!(
        "H\tVN:Z:1.1\nS\t0\tA\nS\t1\tC\nS\t2\tG\nS\t3\tT\nS\t4\t{}\nS\t5\tG\nS\t6\tC\n\
         L\t5\t+\t0\t+\t0M\nL\t0\t+\t1\t+\t0M\nL\t1\t+\t3\t+\t0M\nL\t0\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\n\
         L\t3\t+\t4\t+\t0M\nL\t4\t+\t0\t+\t0M\nL\t3\t+\t6\t+\t0M\n\
         W\tHG1\t1\tchr1\t0\t7\t>5>0>1>3>4>0>1>3>6\nW\tHG2\t1\tchr1\t0\t7\t>5>0>2>3>4>0>1>3>6\n\
         W\tHG3\t1\tchr1\t0\t7\t>5>0>1>3>4>0>2>3>6\n",
        "A".repeat(10_000)
    );
    assert_eq!(
        native_record_lines_from_text(&gfa, "HG1")[1..],
        [
            "HG1#1#chr1:0-7\t3\t>0>3\tC\tG\t60\tPASS\tAC=1;AF=0.3333333333333333;AN=3;NS=3;AT=>1,>2;VARTYPE=SUB;TANGLED=F;ES=>0>3;LV=1;PS=>5>6\tGT\t0\t1\t0",
            "HG1#1#chr1:0-7\t10006\t>0>3_2\tC\tG\t60\tPASS\tAC=1;AF=0.3333333333333333;AN=3;NS=3;AT=>1,>2;VARTYPE=SUB;TANGLED=F;ES=>0>3;LV=1;PS=>5>6\tGT\t0\t0\t1"
        ]
    );
}

#[test]
fn native_gfa_exposes_flubble_decomposition_sites() {
    let gfa = "\
H\tVN:Z:1.0
S\t1\tA
S\t2\tC
S\t3\tG
S\t4\tT
S\t5\tAA
S\t6\tA
S\t7\tCCC
L\t1\t+\t2\t+\t0M
L\t2\t+\t3\t+\t0M
L\t3\t+\t4\t+\t0M
L\t2\t+\t5\t+\t0M
L\t5\t+\t4\t+\t0M
L\t4\t+\t6\t+\t0M
L\t1\t+\t7\t+\t0M
L\t7\t+\t6\t+\t0M
P\tref\t1+,2+,3+,4+,6+\t*
P\tinner_alt\t1+,2+,5+,4+,6+\t*
P\touter_alt\t1+,7+,6+\t*
";
    let graph = NativeGfa::parse(gfa).expect("parse native GFA");
    let decomposition = graph
        .decompose_flubbles(&["ref".to_string()])
        .expect("decompose flubbles");

    assert_eq!(decomposition.reference_path, "ref");
    assert_eq!(
        decomposition
            .sites
            .iter()
            .map(|site| (
                site.id.as_str(),
                site.parent_id.as_deref(),
                site.level,
                site.reference_start_step,
                site.reference_end_step,
                site.is_leaf,
            ))
            .collect::<Vec<_>>(),
        vec![
            (">1>6", None, 0, 0, 4, false),
            (">2>4", Some(">1>6"), 1, 1, 3, true),
        ]
    );

    let leaves = decomposition.leaf_sites_bottom_up();
    assert_eq!(leaves.len(), 1);
    assert_eq!(leaves[0].id, ">2>4");
    assert_eq!(leaves[0].start.token(), ">2");
    assert_eq!(leaves[0].end.token(), ">4");
}

#[test]
fn one_shot_gfa_to_vcf_uses_native_rust_path() {
    let temp = tempfile::tempdir().expect("tempdir");
    let ref_file = temp.path().join("refs.txt");
    let out_vcf = temp.path().join("out.vcf");
    fs::write(&ref_file, "HG1\n").expect("write reference file");

    gfa_to_vcf(
        fixture_path("minimal_substitution.gfa"),
        &out_vcf,
        Some(&ref_file),
    )
    .expect("native one-shot VCF");

    let text = fs::read_to_string(out_vcf).expect("read VCF");
    assert!(text.contains("##source=povu-rs-native\n"));
    assert!(text.contains("HG1#1#chr1\t2\t>0>3\tC\tG\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2"));
}

#[test]
fn native_gfa_to_vcf_matches_lean_insertion_and_deletion_fixtures() {
    assert_eq!(
        native_record_lines("insertion_flubble.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t1\t>0>1\tA\tAG\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>0,>0>2;VARTYPE=INS;TANGLED=F;ES=>0>1;LV=0\tGT\t0\t1"
        ]
    );
    assert_eq!(
        native_record_lines("deletion_flubble.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t1\t>0>1\tAG\tA\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>0>2,>0;VARTYPE=DEL;TANGLED=F;ES=>0>1;LV=0\tGT\t0\t1"
        ]
    );
}

#[test]
fn native_gfa_to_vcf_writes_enclosing_and_nested_sites() {
    // HG3 goes around the inner site through the outer one: its allele is in the outer record
    assert_eq!(
        native_record_lines("nested_deletion.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t2\t>0>5\tCTC\tCC,G\t60\tPASS\tAC=1,1;AF=0.3333333333333333,0.3333333333333333;AN=3;NS=3;AT=>1>3>4,>1>4,>2;VARTYPE=SUB;TANGLED=F;ES=>0>5;LV=0\tGT\t0\t1\t2",
            "HG1#1#chr1\t2\t>1>4\tCT\tC\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>1>3,>1;VARTYPE=DEL;TANGLED=F;ES=>1>4;LV=1;PS=>0>5\tGT\t0\t1\t."
        ]
    );
    assert_eq!(
        native_record_lines("nested_substitution_missing_outer.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t2\t>0>5\tCTC\tCGC,G\t60\tPASS\tAC=1,1;AF=0.3333333333333333,0.3333333333333333;AN=3;NS=3;AT=>1>3>4,>1>6>4,>2;VARTYPE=SUB;TANGLED=F;ES=>0>5;LV=0\tGT\t0\t1\t2",
            "HG1#1#chr1\t3\t>1>4\tT\tG\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>3,>6;VARTYPE=SUB;TANGLED=F;ES=>1>4;LV=1;PS=>0>5\tGT\t0\t1\t."
        ]
    );
    // HG3 skips node 1, so 0 and 1 bound no site: HG2's insertion is written once, in >0>2 (as vg deconstruct)
    let gfa = "S\t0\tAAAA\nS\t1\tC\nS\t2\tGGGG\nS\t3\tT\n\
        L\t0\t+\t1\t+\t0M\nL\t1\t+\t2\t+\t0M\nL\t0\t+\t3\t+\t0M\nL\t3\t+\t1\t+\t0M\nL\t0\t+\t2\t+\t0M\n\
        P\tHG1#1#chr1\t0+,1+,2+\t*\nP\tHG2#1#chr1\t0+,3+,1+,2+\t*\nP\tHG3#1#chr1\t0+,2+\t*\n";
    assert_eq!(
        native_record_lines_from_text(gfa, "HG1"),
        vec![
            "HG1#1#chr1\t4\t>0>2\tAC\tATC,A\t60\tPASS\tAC=1,1;AF=0.3333333333333333,0.3333333333333333;AN=3;NS=3;AT=>0>1,>0>3>1,>0;VARTYPE=SUB;TANGLED=F;ES=>0>2;LV=0\tGT\t0\t1\t2"
        ]
    );
}

#[test]
fn native_gfa_to_vcf_matches_lean_repeat_anchor_fixtures() {
    assert_eq!(
        native_record_lines("repeat_anchor_deletion.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t1\t>0>2\tAA\tA\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>0>1,>0;VARTYPE=DEL;TANGLED=F;ES=>0>2;LV=0\tGT\t0\t1"
        ]
    );
    assert_eq!(
        native_record_lines("repeat_anchor_insertion.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t1\t>0>2\tA\tAA\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>0,>0>1;VARTYPE=INS;TANGLED=F;ES=>0>2;LV=0\tGT\t0\t1"
        ]
    );
}

#[test]
fn native_gfa_to_vcf_matches_lean_complex_and_ordered_fixtures() {
    assert_eq!(
        native_record_lines("complex_substitution_span.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t2\t>0>3\tCG\tTA\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>1>2,>4>5;VARTYPE=SUB;TANGLED=F;ES=>0>3;LV=0\tGT\t0\t1"
        ]
    );
    assert_eq!(
        native_record_lines("two_ordered_substitutions.gfa", "HG1"),
        vec![
            "HG1#1#chr1\t2\t>0>3\tC\tG\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>1,>2;VARTYPE=SUB;TANGLED=F;ES=>0>3;LV=0\tGT\t0\t1",
            "HG1#1#chr1\t4\t>3>6\tA\tC\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>4,>5;VARTYPE=SUB;TANGLED=F;ES=>3>6;LV=0\tGT\t0\t1",
        ]
    );
}

#[test]
fn native_gfa_to_vcf_matches_lean_hairpin_and_linear_fixtures() {
    assert_eq!(
        native_record_lines("hairpin_inversion_subr.gfa", "ref"),
        vec![
            "ref\t2\t>1>5\tACGTA\tTACGT\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>1>2>3>4>5,<5<4<3<2<1;VARTYPE=SUBR;TANGLED=F\tGT\t0\t1"
        ]
    );
    assert!(native_record_lines("linear_no_variant.gfa", "HG1").is_empty());
}

#[test]
fn native_gfa_to_vcf_rejects_unsupported_lean_failure_fixtures() {
    let temp = tempfile::tempdir().expect("tempdir");
    let ref_file = temp.path().join("refs.txt");
    fs::write(&ref_file, "HG1\n").expect("write reference file");

    for fixture in [
        "unsupported_overlap.gfa",
        "malformed_path_missing_overlaps.gfa",
    ] {
        let err = gfa_to_vcf_document(fixture_path(fixture), Some(&ref_file)).unwrap_err();
        assert!(
            matches!(err, Error::InvalidGfa { .. }),
            "expected InvalidGfa for {fixture}, got {err:?}"
        );
    }
}

#[test]
fn native_gfa_to_vcf_merges_crossing_sites() {
    // H1 leaves the reference after node 0 and rejoins at 3, H2 leaves after 1 and rejoins at 4: the windows >0>3 and
    // >1>4 cross, so one site >0>4 spans both
    let gfa = "S\t0\tA\nS\t1\tC\nS\t2\tG\nS\t3\tT\nS\t4\tA\nS\t5\tC\nS\t6\tGG\nS\t7\tTT\n\
        L\t0\t+\t1\t+\t0M\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t3\t+\t4\t+\t0M\nL\t4\t+\t5\t+\t0M\n\
        L\t0\t+\t6\t+\t0M\nL\t6\t+\t3\t+\t0M\nL\t1\t+\t7\t+\t0M\nL\t7\t+\t4\t+\t0M\n\
        P\tR#1#chr1\t0+,1+,2+,3+,4+,5+\t*\nP\tH1#1#chr1\t0+,6+,3+,4+,5+\t*\nP\tH2#1#chr1\t0+,1+,7+,4+,5+\t*\n";
    assert_eq!(
        native_record_lines_from_text(gfa, "R"),
        vec![
            "R#1#chr1\t2\t>0>4\tCGT\tGGT,CTT\t60\tPASS\tAC=1,1;AF=0.3333333333333333,0.3333333333333333;AN=3;NS=3;AT=>1>2>3,>6>3,>1>7;VARTYPE=SUB;TANGLED=F;ES=>0>4;LV=0\tGT\t0\t1\t2"
        ]
    );
}

#[test]
fn native_gfa_to_vcf_walks_far_placed_path_ends() {
    // a path end after a 5-kb deletion is genotyped from its walk, however short
    let gfa = |end_bp: usize| {
        format!(
            "S\t1\t{}\nS\t2\t{}\nS\t3\t{}\nS\t4\tT\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t1\t+\t4\t+\t0M\n\
             L\t4\t+\t3\t+\t0M\nP\tR#1#chr1\t1+,2+,3+\t*\nP\tH#1#chr1\t1+,4+,3+\t*\n",
            "A".repeat(1000),
            "C".repeat(5000),
            "G".repeat(end_bp)
        )
    };
    let ids = |bp| {
        native_record_lines_from_text(&gfa(bp), "R")
            .iter()
            .map(|line| line.split('\t').nth(2).unwrap().to_string())
            .collect::<Vec<_>>()
    };
    assert_eq!(ids(1000), vec![">1>3"]);
    assert_eq!(ids(10), vec![">1>3"]);
}

#[test]
fn native_gfa_to_vcf_n_gaps_as_missing() {
    // H has NN where R has CCCC: a variant by default, missing data with the option
    let gfa = "S\t1\tA\nS\t2\tCCCC\nS\t3\tG\nS\t4\tNN\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\n\
               L\t1\t+\t4\t+\t0M\nL\t4\t+\t3\t+\t0M\nP\tR#1#chr1\t1+,2+,3+\t*\nP\tH#1#chr1\t1+,4+,3+\t*\n";
    let records = |enabled| {
        let graph = NativeGfa::parse(gfa)
            .unwrap()
            .with_n_gaps_as_missing(enabled);
        graph
            .to_vcf_document(&["R".to_string()])
            .unwrap()
            .calls
            .len()
    };
    assert_eq!(records(false), 1);
    assert_eq!(records(true), 0);
}

#[test]
fn native_gfa_to_vcf_anchors_indels_on_last_base() {
    // H deletes node 2 after the 3-bp node 1: anchor C at POS 3, as vg deconstruct
    let gfa =
        "S\t1\tAAC\nS\t2\tG\nS\t3\tT\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t3\t+\t0M\nL\t1\t+\t3\t+\t0M\n\
               P\tR#1#chr1\t1+,2+,3+\t*\nP\tH#1#chr1\t1+,3+\t*\n";
    assert_eq!(
        native_record_lines_from_text(gfa, "R"),
        vec!["R#1#chr1\t3\t>1>3\tCG\tC\t60\tPASS\tAC=1;AF=0.5;AN=2;NS=2;AT=>1>2,>1;VARTYPE=DEL;TANGLED=F;ES=>1>3;LV=0\tGT\t0\t1"]
    );
}
