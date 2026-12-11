#![allow(dead_code)]

//! Pure-Rust SAMv1 BGZF BAM builder + synthetic `29,903`-nt SARS-CoV-2 and `13,136`-nt
//! 8-segment H5N1 packs and barcode sidecars for deterministic end-to-end integration tests.

use flate2::write::DeflateEncoder;
use flate2::{Compression, Crc};
use std::collections::BTreeMap;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

use bircon::pack::{
    BarcodeSidecar, ConstellationMapEntry, ContigBarcodeMatrix, DiagnosticAlleleRow,
    EggmanLandmark, EggmanManifest, LineageEntry, SidecarProvenance,
};

/// Canonical 28-byte SAMv1 §4.1.2 BGZF end-of-file marker block.
pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

pub const CIGAR_M: u8 = 0;
pub const CIGAR_I: u8 = 1;
pub const CIGAR_D: u8 = 2;
pub const CIGAR_S: u8 = 4;

static WORKSPACE_SEQ: AtomicU64 = AtomicU64::new(1);

pub struct TempWorkspace {
    pub dir: PathBuf,
}

impl TempWorkspace {
    pub fn new(label: &str) -> Self {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_nanos())
            .unwrap_or(0);
        let seq = WORKSPACE_SEQ.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "bircon_test_{}_{}_{}_{}",
            label,
            std::process::id(),
            nanos,
            seq
        ));
        fs::create_dir_all(&dir).expect("creating temporary test workspace");
        Self { dir }
    }

    pub fn path(&self, rel: &str) -> PathBuf {
        self.dir.join(rel)
    }
}

impl Drop for TempWorkspace {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

#[derive(Debug, Clone)]
pub struct SyntheticBamRecord {
    pub qname: String,
    pub ref_id: i32,
    pub pos0: i32,
    pub mapq: u8,
    pub flag: u16,
    pub next_ref_id: i32,
    pub next_pos0: i32,
    pub tlen: i32,
    pub cigar: Vec<(u32, u8)>,
    pub seq: Vec<u8>,
    pub quals: Vec<u8>,
    pub aux: Vec<u8>,
}

pub struct BgzfBamBuilder {
    pub refs: Vec<(String, u32)>,
    pub records: Vec<SyntheticBamRecord>,
}

#[inline]
fn base_to_bam_nibble(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' => 8,
        _ => 15, // N
    }
}

/// Pack ASCII bases into SAMv1 4-bit BAM SEQ bytes (high nibble first: base 0 in bits 4..7, base 1 in bits 0..3).
pub fn pack_bam_seq(seq: &[u8]) -> Vec<u8> {
    let mut out = vec![0u8; seq.len().div_ceil(2)];
    for (i, &b) in seq.iter().enumerate() {
        let nib = base_to_bam_nibble(b);
        if i % 2 == 0 {
            out[i / 2] |= nib << 4;
        } else {
            out[i / 2] |= nib;
        }
    }
    out
}

/// Compress an uncompressed byte slice into a sequence of SAMv1 §4.1 BGZF blocks + 28-byte EOF marker.
pub fn encode_bgzf_stream(uncompressed: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(uncompressed.len() / 2 + 64);
    for chunk in uncompressed.chunks(60_000) {
        let mut enc = DeflateEncoder::new(Vec::new(), Compression::default());
        enc.write_all(chunk).expect("BGZF raw deflate write");
        let cdata = enc.finish().expect("BGZF raw deflate finish");

        let mut crc = Crc::new();
        crc.update(chunk);
        let crc32 = crc.sum();
        let isize_u32 = crc.amount();

        let total_block_bytes = 18 + cdata.len() + 8;
        assert!(
            total_block_bytes <= 65_536,
            "BGZF block exceeded 65536 bytes: {}",
            total_block_bytes
        );
        let bsize_minus_1 = (total_block_bytes - 1) as u16;

        // 18-byte BGZF header (`BC\x02\x00` subfield)
        out.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04]); // ID1, ID2, CM=8, FLG=FEXTRA
        out.extend_from_slice(&0u32.to_le_bytes()); // MTIME
        out.push(0x00); // XFL
        out.push(0xff); // OS
        out.extend_from_slice(&6u16.to_le_bytes()); // XLEN = 6
        out.extend_from_slice(b"BC"); // SI1='B', SI2='C'
        out.extend_from_slice(&2u16.to_le_bytes()); // SLEN = 2
        out.extend_from_slice(&bsize_minus_1.to_le_bytes()); // BSIZE = total_block_size - 1

        // Compressed payload + (CRC32, ISIZE) trailer
        out.extend_from_slice(&cdata);
        out.extend_from_slice(&crc32.to_le_bytes());
        out.extend_from_slice(&isize_u32.to_le_bytes());
    }
    out.extend_from_slice(&BGZF_EOF_BLOCK);
    out
}

/// Verify SAMv1 BGZF framing (`BC\x02\x00` headers, valid `BSIZE` chain, and trailing 28-byte EOF block).
pub fn verify_bgzf_framing(bytes: &[u8]) {
    assert!(bytes.len() >= 28, "BGZF stream shorter than 28-byte EOF");
    assert_eq!(
        &bytes[bytes.len() - 28..],
        &BGZF_EOF_BLOCK,
        "Missing canonical 28-byte BGZF EOF trailer"
    );
    let mut off = 0usize;
    let mut n_blocks = 0usize;
    while off < bytes.len() {
        assert!(off + 18 <= bytes.len(), "Truncated BGZF header at {}", off);
        assert_eq!(&bytes[off..off + 4], &[0x1f, 0x8b, 0x08, 0x04]);
        assert_eq!(&bytes[off + 12..off + 16], b"BC\x02\x00");
        let bsize = (u16::from_le_bytes([bytes[off + 16], bytes[off + 17]]) as usize) + 1;
        assert!(
            off + bsize <= bytes.len(),
            "BGZF BSIZE {} overruns file length {}",
            bsize,
            bytes.len()
        );
        off += bsize;
        n_blocks += 1;
    }
    assert_eq!(off, bytes.len());
    assert!(n_blocks >= 2, "Expected >=1 payload block + EOF block");
}

impl BgzfBamBuilder {
    pub fn new(refs: &[(&str, u32)]) -> Self {
        Self {
            refs: refs.iter().map(|(n, l)| ((*n).to_string(), *l)).collect(),
            records: Vec::new(),
        }
    }

    pub fn push_record(&mut self, rec: SyntheticBamRecord) {
        self.records.push(rec);
    }

    #[allow(clippy::too_many_arguments)]
    pub fn add_unpaired_with_mapq_qual(
        &mut self,
        qname: &str,
        ref_id: i32,
        pos_1based: u32,
        is_rev: bool,
        mapq: u8,
        qual: u8,
        seq: &[u8],
        cigar: &[(u32, u8)],
    ) {
        let flag = if is_rev { 0x0010 } else { 0x0000 };
        self.records.push(SyntheticBamRecord {
            qname: qname.to_string(),
            ref_id,
            pos0: (pos_1based as i32) - 1,
            mapq,
            flag,
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            cigar: cigar.to_vec(),
            seq: seq.to_vec(),
            quals: vec![qual; seq.len()],
            aux: Vec::new(),
        });
    }

    pub fn add_unpaired(
        &mut self,
        qname: &str,
        ref_id: i32,
        pos_1based: u32,
        is_rev: bool,
        seq: &[u8],
        cigar: &[(u32, u8)],
    ) {
        self.add_unpaired_with_mapq_qual(qname, ref_id, pos_1based, is_rev, 60, 35, seq, cigar);
    }

    pub fn add_unmapped(&mut self, qname: &str, seq: &[u8]) {
        self.records.push(SyntheticBamRecord {
            qname: qname.to_string(),
            ref_id: -1,
            pos0: -1,
            mapq: 0,
            flag: 0x0004,
            next_ref_id: -1,
            next_pos0: -1,
            tlen: 0,
            cigar: Vec::new(),
            seq: seq.to_vec(),
            quals: vec![35u8; seq.len()],
            aux: Vec::new(),
        });
    }

    #[allow(clippy::too_many_arguments)]
    pub fn add_paired_fragment(
        &mut self,
        qname: &str,
        ref_id: i32,
        r1_pos1: u32,
        r1_seq: &[u8],
        r1_cigar: &[(u32, u8)],
        r2_pos1: u32,
        r2_seq: &[u8],
        r2_cigar: &[(u32, u8)],
    ) {
        let r1_pos0 = (r1_pos1 as i32) - 1;
        let r2_pos0 = (r2_pos1 as i32) - 1;
        let r2_ref_span: i32 = r2_cigar
            .iter()
            .filter_map(|&(len, op)| matches!(op, 0 | 2 | 3 | 7 | 8).then_some(len as i32))
            .sum();
        let tlen = (r2_pos0 + r2_ref_span) - r1_pos0;

        // R1: paired (0x1) | proper_pair (0x2) | mate_reverse (0x20) | first_in_pair (0x40)
        self.records.push(SyntheticBamRecord {
            qname: qname.to_string(),
            ref_id,
            pos0: r1_pos0,
            mapq: 60,
            flag: 0x0001 | 0x0002 | 0x0020 | 0x0040,
            next_ref_id: ref_id,
            next_pos0: r2_pos0,
            tlen,
            cigar: r1_cigar.to_vec(),
            seq: r1_seq.to_vec(),
            quals: vec![35u8; r1_seq.len()],
            aux: Vec::new(),
        });
        // R2: paired (0x1) | proper_pair (0x2) | reverse (0x10) | second_in_pair (0x80)
        self.records.push(SyntheticBamRecord {
            qname: qname.to_string(),
            ref_id,
            pos0: r2_pos0,
            mapq: 60,
            flag: 0x0001 | 0x0002 | 0x0010 | 0x0080,
            next_ref_id: ref_id,
            next_pos0: r1_pos0,
            tlen: -tlen,
            cigar: r2_cigar.to_vec(),
            seq: r2_seq.to_vec(),
            quals: vec![35u8; r2_seq.len()],
            aux: Vec::new(),
        });
    }

    /// Tile paired-end shotgun-like fragments across `1..=haplotype.len()` with zero internal mate gap
    /// (`read_len * 2 >= frag_span`) so all position pairs within `frag_span` are co-sequenced on molecules.
    #[allow(clippy::too_many_arguments)]
    pub fn tile_haplotype_paired(
        &mut self,
        prefix: &str,
        ref_id: i32,
        haplotype: &[u8],
        frag_span: usize,
        read_len: usize,
        step: usize,
        reps_per_step: usize,
    ) {
        let clen = haplotype.len();
        let eff_span = frag_span.min(clen);
        let eff_rlen = read_len.min(eff_span);
        let mut starts: Vec<usize> = (0..=clen - eff_span).step_by(step.max(1)).collect();
        if *starts.last().unwrap_or(&0) != clen - eff_span {
            starts.push(clen - eff_span);
        }
        let mut idx = 0usize;
        for s0 in starts {
            let r1_pos1 = (s0 + 1) as u32;
            let r1_seq = &haplotype[s0..s0 + eff_rlen];
            let r2_s0 = s0 + eff_span - eff_rlen;
            let r2_pos1 = (r2_s0 + 1) as u32;
            let r2_seq = &haplotype[r2_s0..r2_s0 + eff_rlen];
            let cg = [(eff_rlen as u32, CIGAR_M)];
            for _ in 0..reps_per_step {
                let qn = format!("{}_{}", prefix, idx);
                idx += 1;
                self.add_paired_fragment(&qn, ref_id, r1_pos1, r1_seq, &cg, r2_pos1, r2_seq, &cg);
            }
        }
    }

    pub fn to_bgzf_bytes(&self) -> Vec<u8> {
        let mut raw = Vec::with_capacity(4096 + self.records.len() * 256);
        raw.extend_from_slice(b"BAM\x01");

        let mut sam_hdr = String::from("@HD\tVN:1.6\tSO:unsorted\n");
        for (name, len) in &self.refs {
            sam_hdr.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", name, len));
        }
        raw.extend_from_slice(&(sam_hdr.len() as i32).to_le_bytes());
        raw.extend_from_slice(sam_hdr.as_bytes());

        raw.extend_from_slice(&(self.refs.len() as i32).to_le_bytes());
        for (name, len) in &self.refs {
            let l_name = (name.len() + 1) as i32;
            raw.extend_from_slice(&l_name.to_le_bytes());
            raw.extend_from_slice(name.as_bytes());
            raw.push(0u8);
            raw.extend_from_slice(&(*len as i32).to_le_bytes());
        }

        for rec in &self.records {
            let qname_bytes = rec.qname.as_bytes();
            let l_read_name = qname_bytes.len() + 1;
            assert!(l_read_name <= 255, "QNAME exceeds 254 bytes");
            let packed_seq = pack_bam_seq(&rec.seq);
            assert_eq!(rec.quals.len(), rec.seq.len(), "QUAL length != SEQ length");
            let block_size =
                32 + l_read_name + 4 * rec.cigar.len() + packed_seq.len() + rec.quals.len() + rec.aux.len();

            raw.extend_from_slice(&(block_size as i32).to_le_bytes());
            raw.extend_from_slice(&rec.ref_id.to_le_bytes());
            raw.extend_from_slice(&rec.pos0.to_le_bytes());
            raw.push(l_read_name as u8);
            raw.push(rec.mapq);
            raw.extend_from_slice(&4680u16.to_le_bytes()); // BAI leaf bin
            raw.extend_from_slice(&(rec.cigar.len() as u16).to_le_bytes());
            raw.extend_from_slice(&rec.flag.to_le_bytes());
            raw.extend_from_slice(&(rec.seq.len() as i32).to_le_bytes());
            raw.extend_from_slice(&rec.next_ref_id.to_le_bytes());
            raw.extend_from_slice(&rec.next_pos0.to_le_bytes());
            raw.extend_from_slice(&rec.tlen.to_le_bytes());

            raw.extend_from_slice(qname_bytes);
            raw.push(0u8);
            for &(len, op) in &rec.cigar {
                let encoded = (len << 4) | ((op as u32) & 0x0f);
                raw.extend_from_slice(&encoded.to_le_bytes());
            }
            raw.extend_from_slice(&packed_seq);
            raw.extend_from_slice(&rec.quals);
            raw.extend_from_slice(&rec.aux);
        }

        encode_bgzf_stream(&raw)
    }

    pub fn write_to_path(&self, path: &Path) {
        let bytes = self.to_bgzf_bytes();
        verify_bgzf_framing(&bytes);
        fs::write(path, bytes).expect("writing synthetic BGZF BAM");
    }
}

/// Deterministic high-entropy sequence over `{A, C, G}` — guaranteed free of `TAA`/`TAG`/`TGA`
/// stop codons in ALL 3 reading frames and across any ribosomal frameshift or splice junction.
pub fn deterministic_acg_seq(mut state: u64, len: usize) -> Vec<u8> {
    const ALPHABET: [u8; 3] = *b"ACG";
    let mut seq = Vec::with_capacity(len);
    for _ in 0..len {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        seq.push(ALPHABET[(z % 3) as usize]);
    }
    seq
}

pub fn write_fasta_single(path: &Path, header: &str, seq: &[u8]) {
    let mut out = format!(">{}\n", header);
    for chunk in seq.chunks(80) {
        out.push_str(std::str::from_utf8(chunk).unwrap());
        out.push('\n');
    }
    fs::write(path, out).expect("writing FASTA");
}

pub struct SyntheticSc2Fixture {
    pub pack_dir: PathBuf,
    pub sidecar_path: PathBuf,
    pub ref_seq: Vec<u8>,
    pub sidecar: BarcodeSidecar,
    pub lineage_a_sites: Vec<u32>,
    pub lineage_b_sites: Vec<u32>,
    pub lineage_b_sub_extra_site: u32,
}

impl SyntheticSc2Fixture {
    pub fn create(ws: &TempWorkspace) -> Self {
        let pack_dir = ws.path("sc2_pack");
        fs::create_dir_all(&pack_dir).unwrap();

        let mut ref_seq = deterministic_acg_seq(0x5C20_2026, 29_903);
        // Patch exact biological codons for frameshift & cross-codon MNM E2E tests:
        // 1. RdRp -1 ribosomal frameshift slippery site `13466..=13470 = AACGG`:
        //    - RdRp codon 9 / ORF1a codon 4401 `[13466, 13467, 13468] = AAC` (Asn)
        //    - RdRp codon 10 / ORF1b codon 1   `[13468, 13469, 13470] = CGG` (Arg)
        ref_seq[13465..13470].copy_from_slice(b"AACGG");
        // 2. N `28880..=28885 = AGGGGA` (`N:R203` `AGG` + `N:G204` `GGA` for `28881..=28883 GGG->AAC`):
        ref_seq[28879..28885].copy_from_slice(b"AGGGGA");

        // Ensure reference is never `'T'` at any diagnostic barcode site (`alt_base = 'T'`).
        let lineage_a_sites: Vec<u32> = vec![
            // Upstream 5' flank (1..=21500)
            18_980, 19_100, 19_220, 19_940, 20_060, 20_900, 21_260, 21_380,
            // Downstream 3' flank (25401..=29500)
            25_500, 25_620, 26_100, 26_220, 27_100, 27_220, 28_400, 28_520,
        ];
        let lineage_b_sites: Vec<u32> = vec![
            // Upstream & downstream Lineage_B markers (creating dense divergent pairs in all 3 blocks)
            19_040, 20_000, 21_320, 21_440,
            // Internal Spike block (21563..=25384)
            21_620, 21_740, 21_860, 22_500, 22_620, 23_500, 23_620, 24_500, 25_160, 25_280,
            // Downstream Lineage_B markers
            25_560, 26_160, 27_160, 28_460,
        ];
        let lineage_b_sub_extra_site: u32 = 24_800;

        let manifest = EggmanManifest {
            pathogen_name: "sars_cov2".to_string(),
            reference_name: Some("Wuhan-Hu-1".to_string()),
            pack_version: "0.2.0".to_string(),
            snapshot_date: "2026-12-01".to_string(),
            ref_full_len: 29_903,
            coding_start: 266,
            coding_end: 29_674,
            is_segmented: false,
            forbid_intra_segment_recomb: false,
            landmarks: vec![
                EggmanLandmark {
                    short_name: "ORF1a".to_string(),
                    start: 266,
                    end: 13_483,
                },
                EggmanLandmark {
                    short_name: "ORF1b".to_string(),
                    start: 13_468,
                    end: 21_555,
                },
                EggmanLandmark {
                    short_name: "S".to_string(),
                    start: 21_563,
                    end: 25_384,
                },
                EggmanLandmark {
                    short_name: "N".to_string(),
                    start: 28_274,
                    end: 29_533,
                },
            ],
            coding_products: Vec::new(),
        };
        fs::write(
            pack_dir.join("manifest.json"),
            serde_json::to_vec_pretty(&manifest).unwrap(),
        )
        .unwrap();
        write_fasta_single(&pack_dir.join("profiles.fasta"), "Wuhan-Hu-1", &ref_seq);

        let mut site_map: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        for &p in &lineage_a_sites {
            site_map.entry(p).or_default().push(0);
        }
        for &p in &lineage_b_sites {
            let v = site_map.entry(p).or_default();
            v.push(1);
            v.push(2);
        }
        site_map
            .entry(lineage_b_sub_extra_site)
            .or_default()
            .push(2);

        let sites: Vec<DiagnosticAlleleRow> = site_map
            .into_iter()
            .map(|(pos, mut lin_idxs)| {
                lin_idxs.sort_unstable();
                DiagnosticAlleleRow {
                    pos,
                    ref_base: ref_seq[(pos - 1) as usize] as char,
                    alt_base: 'T',
                    lineage_indices: lin_idxs,
                }
            })
            .collect();

        let sidecar = BarcodeSidecar {
            schema_version: "bircon-barcodes/1".to_string(),
            derivation_mode: "pack_profiles".to_string(),
            pathogen_name: "sars_cov2".to_string(),
            is_segmented: false,
            forbid_intra_segment_recomb: false,
            provenance: SidecarProvenance {
                profile_pack: "sc2_pack".to_string(),
                pack_version: "0.2.0".to_string(),
                snapshot_date: "2026-12-01".to_string(),
                designation_release: Some("v1.29".to_string()),
                usher_tree_date: Some("2026-12-01".to_string()),
                input_sha256: BTreeMap::new(),
                matrix_sha256: "a".repeat(64),
            },
            contigs: vec![ContigBarcodeMatrix {
                contig: "NC_045512.2".to_string(),
                length: 29_903,
                coding_start: 266,
                coding_end: 29_674,
                total_lineages_searched: 3,
                invariant_coding_sites: 29_000,
                lineages: vec![
                    LineageEntry {
                        id: "Lineage_A".to_string(),
                        category: "designated".to_string(),
                        eggman_crosswalk: Some("Lineage_A".to_string()),
                        member_profiles: vec!["Lineage_A".to_string()],
                        n_defining_alleles: lineage_a_sites.len(),
                    },
                    LineageEntry {
                        id: "Lineage_B".to_string(),
                        category: "designated".to_string(),
                        eggman_crosswalk: Some("Lineage_B".to_string()),
                        member_profiles: vec!["Lineage_B".to_string()],
                        n_defining_alleles: lineage_b_sites.len(),
                    },
                    LineageEntry {
                        id: "Lineage_B.1".to_string(),
                        category: "designated".to_string(),
                        eggman_crosswalk: Some("Lineage_B".to_string()),
                        member_profiles: vec!["Lineage_B.1".to_string()],
                        n_defining_alleles: lineage_b_sites.len() + 1,
                    },
                ],
                sites,
            }],
            constellations: Vec::new(),
        };

        let sidecar_path = ws.path("sc2_barcodes.json");
        fs::write(&sidecar_path, serde_json::to_vec_pretty(&sidecar).unwrap()).unwrap();

        Self {
            pack_dir,
            sidecar_path,
            ref_seq,
            sidecar,
            lineage_a_sites,
            lineage_b_sites,
            lineage_b_sub_extra_site,
        }
    }

    pub fn haplotype_lineage_a(&self) -> Vec<u8> {
        let mut h = self.ref_seq.clone();
        for &p in &self.lineage_a_sites {
            h[(p - 1) as usize] = b'T';
        }
        h
    }

    pub fn haplotype_lineage_b(&self) -> Vec<u8> {
        let mut h = self.ref_seq.clone();
        for &p in &self.lineage_b_sites {
            h[(p - 1) as usize] = b'T';
        }
        h
    }

    /// Two-breakpoint `A -> B -> A` Spike-swap recombinant:
    /// `1..=21_500` from `Lineage_A`, `21_501..=25_400` from `Lineage_B`, `25_401..=29_903` from `Lineage_A`.
    pub fn haplotype_aba_spike_swap(&self) -> Vec<u8> {
        let ha = self.haplotype_lineage_a();
        let hb = self.haplotype_lineage_b();
        let mut out = ha.clone();
        out[21_500..25_400].copy_from_slice(&hb[21_500..25_400]);
        out
    }
}

pub const FLU_SEGMENTS: [(&str, u32); 8] = [
    ("PB2", 2280),
    ("PB1", 2274),
    ("PA", 2151),
    ("HA", 1704),
    ("NP", 1497),
    ("NA", 1410),
    ("MP", 982),
    ("NS", 838),
];

pub struct SyntheticH5n1Fixture {
    pub pack_dir: PathBuf,
    pub sidecar_path: PathBuf,
    pub seg_seqs: BTreeMap<String, Vec<u8>>,
    pub sidecar: BarcodeSidecar,
    pub b313_sites: BTreeMap<String, Vec<u32>>,
    pub d11_sites: BTreeMap<String, Vec<u32>>,
}

impl SyntheticH5n1Fixture {
    pub fn create(ws: &TempWorkspace) -> Self {
        let pack_dir = ws.path("h5n1_pack");
        fs::create_dir_all(&pack_dir).unwrap();

        let mut seg_seqs = BTreeMap::new();
        let mut concat_seq = Vec::with_capacity(13_136);
        let mut landmarks = Vec::with_capacity(8);
        let mut cur_start = 1u32;

        for (i, &(seg, len)) in FLU_SEGMENTS.iter().enumerate() {
            let mut s = deterministic_acg_seq(0xF10A_0000 + (i as u64), len as usize);
            if seg == "PB2" {
                // PB2 codon 77 (`229..=231`) = `CTC` (Leu) for `PB2:L77=` (`CTC -> TTA` cis vs trans)
                s[228..231].copy_from_slice(b"CTC");
            } else if seg == "MP" {
                // Spliced M2 split codon 9 (`[25, 26, 715]`) = `GCA` (Ala)
                s[24] = b'G';
                s[25] = b'C';
                s[714] = b'A';
                // Spliced M2 codon 31 (`779..=781`) = `AGT` (Ser) for `M2:S31N` (`780 G->A` -> `AAT` Asn)
                s[778..781].copy_from_slice(b"AGT");
            }
            let end = cur_start + len - 1;
            landmarks.push(EggmanLandmark {
                short_name: seg.to_string(),
                start: cur_start,
                end,
            });
            cur_start = end + 1;
            concat_seq.extend_from_slice(&s);
            seg_seqs.insert(seg.to_string(), s);
        }
        assert_eq!(concat_seq.len(), 13_136);

        let manifest = EggmanManifest {
            pathogen_name: "influenza_a_h5n1".to_string(),
            reference_name: Some("FluA-2.3.4.4b-8seg".to_string()),
            pack_version: "0.2.0".to_string(),
            snapshot_date: "2026-12-01".to_string(),
            ref_full_len: 13_136,
            coding_start: 1,
            coding_end: 13_136,
            is_segmented: true,
            forbid_intra_segment_recomb: true,
            landmarks,
            coding_products: Vec::new(),
        };
        fs::write(
            pack_dir.join("manifest.json"),
            serde_json::to_vec_pretty(&manifest).unwrap(),
        )
        .unwrap();
        write_fasta_single(&pack_dir.join("profiles.fasta"), "FluA_Ref_8seg", &concat_seq);

        let mut b313_sites: BTreeMap<String, Vec<u32>> = BTreeMap::new();
        let mut d11_sites: BTreeMap<String, Vec<u32>> = BTreeMap::new();
        let mut contigs = Vec::with_capacity(8);

        // Sort contigs in BTreeMap order (`HA..PB2`) matching `LoadedPack.ref_seqs`
        for (seg, rseq) in &seg_seqs {
            let clen = rseq.len() as u32;
            // 6 diagnostic sites per lineage (12 total >= 5-site flu minimum), spaced ~70-90 bp apart
            // inside `[80 .. clen-80]` and avoiding PB2 229..231 and MP 779..781 / 715.
            let b_pos: Vec<u32> = (0..6).map(|k| 110 + k * 90).collect();
            let d_pos: Vec<u32> = (0..6).map(|k| 155 + k * 90).collect();

            let mut rows = Vec::with_capacity(12);
            for &p in &b_pos {
                rows.push(DiagnosticAlleleRow {
                    pos: p,
                    ref_base: rseq[(p - 1) as usize] as char,
                    alt_base: 'T',
                    lineage_indices: vec![0],
                });
            }
            for &p in &d_pos {
                rows.push(DiagnosticAlleleRow {
                    pos: p,
                    ref_base: rseq[(p - 1) as usize] as char,
                    alt_base: 'T',
                    lineage_indices: vec![1],
                });
            }
            rows.sort_by_key(|r| r.pos);

            b313_sites.insert(seg.clone(), b_pos);
            d11_sites.insert(seg.clone(), d_pos);

            contigs.push(ContigBarcodeMatrix {
                contig: seg.clone(),
                length: clen,
                coding_start: 1,
                coding_end: clen,
                total_lineages_searched: 2,
                invariant_coding_sites: clen.saturating_sub(12),
                lineages: vec![
                    LineageEntry {
                        id: "B3.13".to_string(),
                        category: "genoflu".to_string(),
                        eggman_crosswalk: Some("B3.13".to_string()),
                        member_profiles: vec!["B3.13".to_string()],
                        n_defining_alleles: 6,
                    },
                    LineageEntry {
                        id: "D1.1".to_string(),
                        category: "genoflu".to_string(),
                        eggman_crosswalk: Some("D1.1".to_string()),
                        member_profiles: vec!["D1.1".to_string()],
                        n_defining_alleles: 6,
                    },
                ],
                sites: rows,
            });
        }

        let all_b313: BTreeMap<String, String> = FLU_SEGMENTS
            .iter()
            .map(|(s, _)| ((*s).to_string(), "B3.13".to_string()))
            .collect();
        let all_d11: BTreeMap<String, String> = FLU_SEGMENTS
            .iter()
            .map(|(s, _)| ((*s).to_string(), "D1.1".to_string()))
            .collect();

        let sidecar = BarcodeSidecar {
            schema_version: "bircon-barcodes/1".to_string(),
            derivation_mode: "pack_profiles".to_string(),
            pathogen_name: "influenza_a_h5n1".to_string(),
            is_segmented: true,
            forbid_intra_segment_recomb: true,
            provenance: SidecarProvenance {
                profile_pack: "h5n1_pack".to_string(),
                pack_version: "0.2.0".to_string(),
                snapshot_date: "2026-12-01".to_string(),
                designation_release: None,
                usher_tree_date: None,
                input_sha256: BTreeMap::new(),
                matrix_sha256: "b".repeat(64),
            },
            contigs,
            constellations: vec![
                ConstellationMapEntry {
                    genotype_label: "B3.13".to_string(),
                    category: "genoflu".to_string(),
                    structural_formula: "8xB3.13".to_string(),
                    segment_donors: all_b313,
                },
                ConstellationMapEntry {
                    genotype_label: "D1.1".to_string(),
                    category: "genoflu".to_string(),
                    structural_formula: "8xD1.1".to_string(),
                    segment_donors: all_d11,
                },
            ],
        };

        let sidecar_path = ws.path("h5n1_barcodes.json");
        fs::write(&sidecar_path, serde_json::to_vec_pretty(&sidecar).unwrap()).unwrap();

        Self {
            pack_dir,
            sidecar_path,
            seg_seqs,
            sidecar,
            b313_sites,
            d11_sites,
        }
    }

    pub fn segment_haplotype(&self, seg: &str, donor: &str) -> Vec<u8> {
        let mut h = self.seg_seqs[seg].clone();
        let sites = match donor {
            "B3.13" => &self.b313_sites[seg],
            "D1.1" => &self.d11_sites[seg],
            _ => panic!("unknown synthetic flu donor {}", donor),
        };
        for &p in sites {
            h[(p - 1) as usize] = b'T';
        }
        h
    }
}
