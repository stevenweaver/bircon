/**
 * Sibling TypeScript types to `PrecomputedResult` for `brc-analytics`
 * (`feature/rhiztype-h5n1-integration`) and `brc-surveillance` dossier rendering.
 *
 * Generated from `sample_mixture_results.yaml`.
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
  breakpoint_ci?: BreakpointInterval | null;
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
  workflow_trs_id?: string;
  workflow_version?: string;
  invocation_id?: string;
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
  breakpoint_ci?: BreakpointInterval | null;
  identifiability: ContigIdentifiability;
  per_segment?: SegmentMixtureResult[] | null;
  segment_concordance?: SegmentConcordance | null;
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
