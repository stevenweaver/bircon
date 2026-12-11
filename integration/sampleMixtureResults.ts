/**
 * Sibling TypeScript types to `PrecomputedResult` for `brc-analytics`
 * (`feature/rhiztype-h5n1-integration`) and `brc-surveillance` dossier rendering.
 *
 * Synchronized 1:1 with `sample_mixture_results.yaml` (`bircon-sample-mixture/2`).
 */

export type CisTransVerdict =
  | "CLONAL"
  | "SAMPLE_MIXTURE"
  | "ISOLATE_MOSAIC"
  | "INDETERMINATE";

export interface CollapsedMarkerReason {
  pos: number;
  reason: "amplicon_dropout" | "primer_footprint_masked" | string;
  raw_depth: number;
  unmasked_depth: number;
}

export interface NearTieCompetitor {
  equivalence_class_id: string;
  member_lineages: string[];
  covered_hamming_distance: number;
  distinguishing_positions: number[];
  effective_distinguishing_depth: number;
  delta_mdl_bits: number;
}

export interface ContigIdentifiability {
  status:
    | "IDENTIFIABLE"
    | "DEGENERATE_EQUIVALENCE_CLASSES"
    | "NEAR_TIE_WARNING"
    | "INSUFFICIENT_BARCODE_COVERAGE"
    | string;
  covered_barcode_sites: number;
  total_barcode_sites: number;
  primer_masked_barcode_sites: number;
  dropout_barcode_sites: number;
  catalog_lineages_total: number;
  distinct_covered_classes: number;
  dropout_unidentifiable_lineages: string[];
  support_gram_condition_number?: number | null;
  solver_kkt_gap: number;
  solver_converged: boolean;
  coverage_assumed_from_median: boolean;
}

export interface AbundanceEstimate {
  lineage: string;
  equivalence_class_id: string;
  member_lineages: string[];
  is_degenerate_class: boolean;
  eggman_crosswalk?: string | null;
  theta: number;
  ci: [number, number];
  usable_defining_sites: number;
  total_defining_sites: number;
  collapsed_because?: CollapsedMarkerReason[];
  near_tie_competitors?: NearTieCompetitor[];
}

export interface BreakpointInterval {
  contig: string;
  position: number;
  ci_low: number;
  ci_high: number;
  donor_5prime: string;
  donor_3prime: string;
  p_fisher?: number | null;
  p_mosaic_binomial?: number | null;
  n11: number;
  n12: number;
  n21: number;
  n22: number;
}

export interface PairPhasingEvidence {
  contig: string;
  lineage_a: string;
  lineage_b: string;
  pos1: number;
  pos2: number;
  base_a1: string;
  base_b1: string;
  base_a2: string;
  base_b2: string;
  n11: number;
  n12: number;
  n21: number;
  n22: number;
  p_fisher?: number | null;
  p_mosaic_binomial?: number | null;
  log2_odds_ratio: number;
  classification:
    | "TRANS_MIXTURE"
    | "CIS_MOSAIC_AB"
    | "CIS_MOSAIC_BA"
    | "MONOMORPHIC_A"
    | "MONOMORPHIC_B"
    | "UNINFORMATIVE"
    | string;
}

export interface PhasingSummary {
  verdict: CisTransVerdict;
  n_informative_pairs: number;
  n_spanned_divergent_pairs: number;
  n_total_divergent_pairs: number;
  n_trans_mixture_pairs: number;
  n_cis_mosaic_pairs: number;
  breakpoints: BreakpointInterval[];
  top_pair_evidence: PairPhasingEvidence[];
}

export interface SegmentMixtureResult {
  segment: string;
  total_lineages_searched: number;
  n_evaluated_sites: number;
  rho_overdispersion: number;
  mdl_total_bits: number;
  mdl_model_bits: number;
  mdl_data_bits: number;
  abundances: AbundanceEstimate[];
  residual_mass: number;
  n_residual_transmitted_sites: number;
  verdict: CisTransVerdict;
  n_informative_pairs: number;
  breakpoints: BreakpointInterval[];
  identifiability: ContigIdentifiability;
}

export interface SegmentConcordance {
  n_segments_expected: number;
  segments_evaluated: number;
  segments_missing: string[];
  all_segments_single_dominant: boolean;
  dominant_donors_by_segment: Record<string, string>;
  dominant_thetas_by_segment: Record<string, number>;
  matched_compendium_genotype?: string | null;
  is_unlisted_reassortant: boolean;
  concordance_summary: string;
}

export interface MixtureProvenance {
  workflow_trs_id?: string | null;
  workflow_version?: string | null;
  invocation_id?: string | null;
  tool_name: string;
  tool_version: string;
  profile_pack: string;
  pack_version: string;
  snapshot_date: string;
  designation_release?: string | null;
  usher_tree_date?: string | null;
  barcode_matrix_sha256: string;
  primer_scheme_inferred: string;
  mask_policy: string;
  min_mapq?: number | null;
}

export interface SampleMixtureResult {
  schema_version: string;
  run_id: string;
  is_segmented: boolean;
  rho_overdispersion: number;
  mdl_total_bits: number;
  abundances: AbundanceEstimate[];
  residual_mass: number;
  n_residual_transmitted_sites: number;
  verdict: CisTransVerdict;
  consensus_mixture_gate_blocked: boolean;
  n_informative_pairs: number;
  breakpoints: BreakpointInterval[];
  identifiability: ContigIdentifiability;
  per_segment?: SegmentMixtureResult[] | null;
  segment_concordance?: SegmentConcordance | null;
  phasing_details?: PhasingSummary | null;
  provenance: MixtureProvenance;
}

export interface SampleMixtureResultsDataset {
  results: SampleMixtureResult[];
}

/**
 * Client-side WebAssembly table-screening surface (`bircon.wasm`, mirroring `eggman-worker.js`).
 * Scoped strictly to table-level operations (never ships BAMs or runs combinatorial MDL in browser).
 */
export interface BirconWasmBindings {
  bircon_version(): string;
  primers_from_table_json(inputJson: string): unknown;
  screen_variant_table_json(variantTable: string, sidecarJson: string): unknown;
}
