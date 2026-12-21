# `utilities`

Helper functions used across the package.

---

## File and setup helpers

### `read_genes_information`

```python
read_genes_information(filename: str) -> tuple[list[str], list[float], list[float], list[int], list[float]]
                     | tuple[list[str], list[str], list[float], list[float], list[int], list[float]]
```

Read a tab-delimited gene file. Two column layouts are accepted:

- **5-column** `gene_name  TSS_bp  length_bp  direction  RNAP_on_rate` — returns `(gene_names, TSSes_nm, gene_lengths_nm, gene_directions, RNAP_on_rates)`.
- **6-column** `gene_name  chromosome  TSS_bp  length_bp  direction  RNAP_on_rate` — returns `(gene_names, gene_chromosomes, TSSes_nm, gene_lengths_nm, gene_directions, RNAP_on_rates)` where `gene_chromosomes` is the list of chromosome identifiers.

Positions and lengths are converted from bp to nm (`× 0.34`). Any other column count raises `ValueError`.

### `construct_genomic_setup`

```python
construct_genomic_setup(
    filename: str,
    chromatin_type: str,
    promoter_mode: str = 'constitutive',
    RNAP_recruitment_mode: str = 'constant',
    buffer_length: float = 10000.0 * 0.34,
    **kwargs,
) -> GenomicSetup
```

Read a gene file and construct a `GenomicSetup` in one call. `RNAP_recruitment_mode` (`'constant'` by default, or `'sigma_dependent'`) is forwarded to `GenomicSetup`, along with any `RNAP_recruitment_sigma_dependence_*` kwargs. Accepts both the five-column single-chromosome format and the six-column multi-chromosome format (see `read_genes_information`). When multiple distinct chromosome identifiers are detected, automatically computes `chromosomes_end_positions` (laying chromosomes end-to-end in reverse order of first appearance), sets `are_multiple_chromosomes_present=True`, and passes both to `GenomicSetup`. Calls `read_regulatory_network` using the optional kwarg `regulatory_network_file`; the key is consumed before the remaining `**kwargs` are forwarded to the `GenomicSetup` constructor.

### `read_regulatory_network`

```python
read_regulatory_network(
    gene_names: list[str],
    filename: str | None,
) -> tuple[dict[str, dict[str, int]], dict[str, dict[str, float]], dict[str, dict[str, float]], dict[str, dict[str, float]]]
```

Read a tab-delimited regulatory network file and return `(network, lambda_parameters, Theta_parameters, n_parameters)` — all keyed by `(source_gene, target_gene)`. The file must have a header row followed by one edge per line with columns `Source`, `Target`, `Type`, `lambda`, `Theta`, `n`. Gene names must match entries in `gene_names`; any other name raises `ValueError`. Pass `filename=None` to get an empty (all-zero) network for a no-regulation setup.

---

## Sampling

### `select_event_based_on_propensities`

```python
select_event_based_on_propensities(rates_vector: list[float], p: float) -> int | None
```

Pick the smallest index `k` such that `cumulative_rates[k] >= p × sum(rates_vector)`. Returns `None` if `sum(rates_vector)` is zero, or if floating-point rounding leaves `p` just above the final cumulative sum so that no index matches.

### `get_segment_start_end`

```python
get_segment_start_end(segments_lengths: list[float], segment_index: int, clamp_left: float) -> tuple[float, float]
```

Returns the `(start, end)` coordinates of the segment at `segment_index`, with segments ordered right to left as elsewhere. Raises `ValueError` if `segment_index` is outside `0 .. len(segments_lengths) - 1`.

---

## Spatial lookups

### `get_spot_segment_index`

```python
get_spot_segment_index(spot: float, segments_lengths: list[float]) -> int
```

Returns the right-to-left segment index containing `spot`.

### `get_nucleosome_occupied_fraction_per_segment`

```python
get_nucleosome_occupied_fraction_per_segment(model, segments_lengths, segment_index) -> float
```

Fraction of segment length covered by bound nucleosomes (range `[0, 1]`). Used by the eukaryotic torque law.

### `get_ordering_of_RNAPs_and_proteins`

```python
get_ordering_of_RNAPs_and_proteins(model, RNAP_gene_index, state_vector, topological_barrier_proteins_only: bool = False) -> tuple[list[float], list[str]]
```

Returns `(positions, ids)` sorted left to right. `ids` are `'RNAP'` or the species index as a string.

### `get_nearest_steric_obstacles_for_RNAP`

```python
get_nearest_steric_obstacles_for_RNAP(RNAP_index, RNAP_pos, sorted_positions, sorted_ids) -> tuple[float|None, str|None, float|None, str|None]
```

Returns `(left_pos, left_id, right_pos, right_id)` for the nearest obstacles on either side; `None` if no obstacle on that side.

---

## Steric checks

### `get_TSS_steric_hindrance_status`

```python
get_TSS_steric_hindrance_status(model, TSS_position, RNAP_gene_index, state_vector) -> tuple[int, float, int]
```

Returns `(status, blocking_position, blocking_id)`. `status` is 1 if any RNAP, nucleosome, or generic steric-barrier protein is within the TSS exclusion zone, else 0. `blocking_id` is `-1` for an RNAP, otherwise the binding-protein species index. Used by the recruitment handler.

### `is_protein_binding_blocked`

```python
is_protein_binding_blocked(model, RNAP_gene_index, state_vector, protein_index, binding_position) -> int
```

Returns 1 if a candidate binding event for species `protein_index` at `binding_position` would overlap an existing RNAP, nucleosome, or other protein. For nucleosome binding events, two exclusion checks are applied: (1) nucleosome–nucleosome exclusion using `per_nucleosome_DNA_length + nucleosome_linker_length`, and (2) nucleosome–generic-protein exclusion using `(generic_binding_protein_diameter + per_nucleosome_DNA_length + nucleosome_linker_length) / 2`.

### `get_steric_hindrance_factor`

```python
get_steric_hindrance_factor(model, separation: float, steric_hindrance_distance: float) -> float
```

Soft tanh ramp `0.5 (1 + tanh((separation − steric_hindrance_distance) / λ))` with `λ = steric_hindrance_constraint_parameter`.

### `check_separation_between_nucleosomes`

```python
check_separation_between_nucleosomes(model: Model) -> None
```

Asserts that bound nucleosomes are pairwise separated by at least `per_nucleosome_DNA_length + nucleosome_linker_length`.

### `check_separation_between_nucleosomes_and_RNAPs`

```python
check_separation_between_nucleosomes_and_RNAPs(model, RNAP_gene_index, state_vector) -> None
```

Asserts that no RNAP overlaps a bound nucleosome.

---

## Misc

### `find_and_remove_from_list`

```python
find_and_remove_from_list(lst: list[float], value: float, tolerance: float = 1e-6) -> None
```

Remove the first occurrence of `value` (within tolerance) from `lst`. Raises if not found.

### `print_list`

```python
print_list(name: str, lst: list[float]) -> None
```

Tabbed printout for debugging.
