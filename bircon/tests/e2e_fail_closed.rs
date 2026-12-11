mod common;

use common::{BgzfBamBuilder, SyntheticSc2Fixture, TempWorkspace, CIGAR_M};
use std::process::Command;

#[test]
fn test_fail_closed_4x3_empty_unmapped_and_low_mapq_matrix() {
    let ws = TempWorkspace::new("fail_closed_4x3");
    let fix = SyntheticSc2Fixture::create(&ws);
    let bircon_exe = env!("CARGO_BIN_EXE_bircon");

    // Condition 1: Zero-record BAM (valid header + BGZF EOF, 0 alignment records)
    let zero_builder = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    let zero_bam = ws.path("zero_reads.bam");
    zero_builder.write_to_path(&zero_bam);

    // Condition 2: Unmapped-only BAM (`flag = 0x04`)
    let mut unmapped_builder = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    for k in 0..20 {
        unmapped_builder.add_unmapped(&format!("unm_{}", k), &fix.ref_seq[0..150]);
    }
    let unmapped_bam = ws.path("unmapped_only.bam");
    unmapped_builder.write_to_path(&unmapped_bam);

    // Condition 3: Mapped primary reads all below default `--min-mapq 20` (`mapq = 5`)
    let mut low_mapq_builder = BgzfBamBuilder::new(&[("NC_045512.2", 29_903)]);
    let hap_a = fix.haplotype_lineage_a();
    let rlen = 150usize;
    let cg = [(rlen as u32, CIGAR_M)];
    for s0 in (0..=29_903 - rlen).step_by(75) {
        for rep in 0..8 {
            low_mapq_builder.add_unpaired_with_mapq_qual(
                &format!("lowmq_{}_{}", s0, rep),
                0,
                (s0 + 1) as u32,
                rep % 2 == 1,
                5, // MAPQ 5 < default 20
                35,
                &hap_a[s0..s0 + rlen],
                &cg,
            );
        }
    }
    let low_mapq_bam = ws.path("low_mapq_only.bam");
    low_mapq_builder.write_to_path(&low_mapq_bam);

    let bams = [
        ("zero_reads", &zero_bam),
        ("unmapped_only", &unmapped_bam),
        ("low_mapq_only", &low_mapq_bam),
    ];

    for (cond_label, bam_path) in bams {
        let bam_str = bam_path.to_str().unwrap();
        let pack_str = fix.pack_dir.to_str().unwrap();
        let bc_str = fix.sidecar_path.to_str().unwrap();

        let subcommands: Vec<(&str, Vec<String>)> = vec![
            (
                "primers",
                vec![
                    "primers".into(),
                    "--bam".into(),
                    bam_str.into(),
                    "--pack".into(),
                    pack_str.into(),
                    "--out-json".into(),
                    ws.path(&format!("p_{}.json", cond_label)).to_string_lossy().into_owned(),
                ],
            ),
            (
                "call",
                vec![
                    "call".into(),
                    "--bam".into(),
                    bam_str.into(),
                    "--pack".into(),
                    pack_str.into(),
                    "--auto-primers".into(),
                    "false".into(),
                    "--out-tsv".into(),
                    ws.path(&format!("c_{}.tsv", cond_label)).to_string_lossy().into_owned(),
                ],
            ),
            (
                "consensus",
                vec![
                    "consensus".into(),
                    "--bam".into(),
                    bam_str.into(),
                    "--pack".into(),
                    pack_str.into(),
                    "--auto-primers".into(),
                    "false".into(),
                    "--out-fasta".into(),
                    ws.path(&format!("cons_{}.fa", cond_label)).to_string_lossy().into_owned(),
                ],
            ),
            (
                "demix",
                vec![
                    "demix".into(),
                    "--bam".into(),
                    bam_str.into(),
                    "--pack".into(),
                    pack_str.into(),
                    "--barcodes".into(),
                    bc_str.into(),
                    "--auto-primers".into(),
                    "false".into(),
                    "--out-json".into(),
                    ws.path(&format!("d_{}.json", cond_label)).to_string_lossy().into_owned(),
                ],
            ),
        ];

        for (sub_name, args) in subcommands {
            let out = Command::new(bircon_exe)
                .args(&args)
                .output()
                .expect("run bircon subcommand");
            assert!(
                !out.status.success(),
                "`bircon {}` MUST fail closed on `{}` BAM, but exited 0",
                sub_name,
                cond_label
            );
            if cond_label == "low_mapq_only" {
                let stderr = String::from_utf8_lossy(&out.stderr);
                assert!(
                    stderr.to_ascii_lowercase().contains("mapq"),
                    "`bircon {}` on low_mapq_only should mention MAPQ filter in stderr, got: {}",
                    sub_name,
                    stderr
                );
            }
        }
    }

    // Lowering `--min-mapq 5` on `low_mapq_only.bam` must allow all 4 subcommands to succeed!
    let low_str = low_mapq_bam.to_str().unwrap();
    let pack_str = fix.pack_dir.to_str().unwrap();
    let bc_str = fix.sidecar_path.to_str().unwrap();

    for args in [
        vec![
            "primers",
            "--bam",
            low_str,
            "--pack",
            pack_str,
            "--min-mapq",
            "5",
            "--out-json",
            ws.path("ok_p.json").to_str().unwrap(),
        ],
        vec![
            "call",
            "--bam",
            low_str,
            "--pack",
            pack_str,
            "--min-mapq",
            "5",
            "--out-tsv",
            ws.path("ok_c.tsv").to_str().unwrap(),
        ],
        vec![
            "consensus",
            "--bam",
            low_str,
            "--pack",
            pack_str,
            "--min-mapq",
            "5",
            "--out-fasta",
            ws.path("ok_cons.fa").to_str().unwrap(),
        ],
        vec![
            "demix",
            "--bam",
            low_str,
            "--pack",
            pack_str,
            "--barcodes",
            bc_str,
            "--min-mapq",
            "5",
            "--out-json",
            ws.path("ok_d.json").to_str().unwrap(),
        ],
    ] {
        let out = Command::new(bircon_exe).args(&args).output().unwrap();
        assert!(
            out.status.success(),
            "`bircon {}` with --min-mapq 5 failed: {}",
            args[0],
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[test]
fn test_cli_invalid_numeric_flags_and_conflicts_fail_closed() {
    let bircon_exe = env!("CARGO_BIN_EXE_bircon");

    let bad_invocations: &[&[&str]] = &[
        &[
            "demix",
            "--bam",
            "a.bam",
            "--variants",
            "b.tsv",
            "--pack",
            "p",
            "--barcodes",
            "bc.json",
            "--out-json",
            "o.json",
        ],
        &[
            "consensus",
            "--bam",
            "a.bam",
            "--pack",
            "p",
            "--min-indel-freq",
            "0.0",
            "--out-fasta",
            "o.fa",
        ],
        &[
            "consensus",
            "--bam",
            "a.bam",
            "--pack",
            "p",
            "--min-indel-freq",
            "NaN",
            "--out-fasta",
            "o.fa",
        ],
        &[
            "call",
            "--bam",
            "a.bam",
            "--pack",
            "p",
            "--min-freq",
            "1.5",
            "--out-tsv",
            "o.tsv",
        ],
        &[
            "primers",
            "--bam",
            "a.bam",
            "--pack",
            "p",
            "--z-threshold",
            "-2.0",
            "--out-json",
            "o.json",
        ],
        &[
            "demix",
            "--bam",
            "a.bam",
            "--pack",
            "p",
            "--barcodes",
            "bc.json",
            "--override-rho",
            "1.0",
            "--out-json",
            "o.json",
        ],
        &[
            "demix",
            "--bam",
            "a.bam",
            "--pack",
            "p",
            "--barcodes",
            "bc.json",
            "--max-support",
            "0",
            "--out-json",
            "o.json",
        ],
    ];

    for args in bad_invocations {
        let out = Command::new(bircon_exe).args(*args).output().unwrap();
        assert!(
            !out.status.success(),
            "expected invalid CLI invocation {:?} to fail closed",
            args
        );
    }
}
