use std::fs;
use std::process::Command;

#[test]
fn test_cli_relative_out_json_and_trailing_newlines() {
    let tmp_dir = std::env::temp_dir().join(format!(
        "bircon_barcodes_cli_rel_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&tmp_dir);
    let pack_dir = tmp_dir.join("mini_pack");
    fs::create_dir_all(&pack_dir).unwrap();

    fs::write(
        pack_dir.join("manifest.json"),
        r#"{
            "pathogen_name": "SARS-CoV-2",
            "reference_name": "NC_045512.2",
            "pack_version": "0.2.0",
            "snapshot_date": "2026-01-01",
            "ref_full_len": 15,
            "coding_start": 4,
            "coding_end": 12,
            "is_segmented": false,
            "forbid_intra_segment_recomb": false,
            "landmarks": []
        }"#,
    )
    .unwrap();
    fs::write(
        pack_dir.join("profiles.fasta"),
        ">B\nAAAAAAAAAAAAAAA\n>JN.1\nAAAACAAAAAGAAAA\n",
    )
    .unwrap();

    let bin = env!("CARGO_BIN_EXE_bircon-barcodes");

    // 1. Bare relative --out-json and --out-tsv (parent() == Some("")) in `build`
    let status_build = Command::new(bin)
        .current_dir(&tmp_dir)
        .args([
            "build",
            "--pack",
            "mini_pack",
            "--out-json",
            "relative_sidecar.json",
            "--out-tsv",
            "relative_sidecar.tsv",
        ])
        .status()
        .expect("spawn bircon-barcodes build");
    assert!(status_build.success(), "bircon-barcodes build failed on relative --out-json");

    let sidecar_json = fs::read(tmp_dir.join("relative_sidecar.json")).unwrap();
    assert!(
        sidecar_json.ends_with(b"\n"),
        "build --out-json must end with trailing newline"
    );
    let parsed_sidecar: serde_json::Value = serde_json::from_slice(&sidecar_json).unwrap();
    assert_eq!(parsed_sidecar["schema_version"], "bircon-barcode-sidecar/1");

    let sidecar_tsv = fs::read(tmp_dir.join("relative_sidecar.tsv")).unwrap();
    assert!(
        sidecar_tsv.ends_with(b"\n"),
        "build --out-tsv must end with trailing newline"
    );

    // 2. Verify parity on the relative sidecar output
    let status_verify = Command::new(bin)
        .current_dir(&tmp_dir)
        .args([
            "verify",
            "--sidecar",
            "relative_sidecar.json",
            "--pack",
            "mini_pack",
        ])
        .status()
        .expect("spawn bircon-barcodes verify");
    assert!(status_verify.success(), "bircon-barcodes verify failed");

    // 3. Bare relative --out-json in `walk-usher` with bare alias "EG" -> ("XBB.1.9.2", true)
    fs::write(
        tmp_dir.join("tree.json"),
        r#"[
            {"node_id": "root", "parent_id": null, "mutations": [], "assigned_lineage": "B"},
            {"node_id": "n1", "parent_id": "root", "mutations": [{"pos": 5, "ref_base": "A", "alt_base": "C"}], "assigned_lineage": "EG"}
        ]"#,
    )
    .unwrap();
    fs::write(
        tmp_dir.join("alias_key.json"),
        r#"{"B": "", "EG": "XBB.1.9.2", "XBB": ["BJ.1", "BM.1.1.1"]}"#,
    )
    .unwrap();
    fs::write(tmp_dir.join("ref.fasta"), ">NC_045512.2\nAAAAAAAAAAAAAAA\n").unwrap();

    let status_walk = Command::new(bin)
        .current_dir(&tmp_dir)
        .args([
            "walk-usher",
            "--tree-json",
            "tree.json",
            "--alias-key-json",
            "alias_key.json",
            "--ref-fasta",
            "ref.fasta",
            "--lineage",
            "EG",
            "--node-id",
            "n1",
            "--out-json",
            "relative_walk.json",
        ])
        .status()
        .expect("spawn bircon-barcodes walk-usher");
    assert!(
        status_walk.success(),
        "bircon-barcodes walk-usher failed on relative --out-json"
    );

    let walk_json = fs::read(tmp_dir.join("relative_walk.json")).unwrap();
    assert!(
        walk_json.ends_with(b"\n"),
        "walk-usher --out-json must end with trailing newline"
    );
    let parsed_walk: serde_json::Value = serde_json::from_slice(&walk_json).unwrap();
    assert_eq!(parsed_walk["expanded_alias"], "XBB.1.9.2");
    assert_eq!(parsed_walk["is_recombinant"], true);
    assert_eq!(parsed_walk["alleles"]["5"], "C");

    let _ = fs::remove_dir_all(&tmp_dir);
}
