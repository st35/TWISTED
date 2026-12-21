# `model_setup`

Data classes the user constructs.

---

## class `GenomicSetup`

```python
GenomicSetup(
    chromatin_type: str,
    gene_names: list[str],
    TSSes: list[float],
    gene_lengths: list[float],
    gene_directions: list[int],
    RNAP_on_rates: list[float],
    promoter_mode: str,
    RNAP_recruitment_mode: str,
    buffer_length: float,
    are_multiple_chromosomes_present: bool,
    regulatory_network_information: tuple[dict, dict, dict, dict],
    chromosomes_end_positions: list[float] = [],
    **kwargs,
)
```

Holds the genomic layout: chromatin type, gene table, promoter mode, and DNA extents. `clamp_right` is computed automatically from gene 0: `TSSes[0] + gene_lengths[0] + buffer_length` for a `+1` first gene, or `TSSes[0] + buffer_length` for a `−1` first gene.

`regulatory_network_information` is a 4-tuple `(network, lambda_parameters, Theta_parameters, n_parameters)` as returned by `read_regulatory_network`. Supply `read_regulatory_network(gene_names, None)` for a no-regulation setup. `construct_genomic_setup` handles this automatically via the optional `regulatory_network_file` kwarg.

`are_multiple_chromosomes_present` signals that the gene list spans more than one chromosome. When `True`, `chromosomes_end_positions` must be a sorted list of cumulative end positions (nm) — one per chromosome. `Model` uses these to insert permanent `'chromosome_barrier'` `BindingProtein` molecules at each internal boundary and to partition `self.Lk` into one segment per chromosome. `construct_genomic_setup` sets both automatically for six-column gene files; direct construction of `GenomicSetup` requires them explicitly.

`chromatin_type` ∈ `{'prokaryotic', 'eukaryotic'}`. `promoter_mode` ∈ `{'constitutive', 'non-constitutive'}`. For `'non-constitutive'`, the kwarg `TF_on_off_rates: list[tuple[float, float]]` is required — one `(TF_on_rate, TF_off_rate)` pair per gene (s⁻¹). For `'constitutive'`, `TF_on_off_rates` defaults to `[(0.0, 0.0), ...]` and is unused.

`RNAP_recruitment_mode` ∈ `{'constant', 'sigma_dependent'}`. For `'sigma_dependent'`, the recruitment rate of an ON promoter is multiplied by `½[1 − tanh((σ_TSS − σ_th) / s)]`, where `σ_th` is the optional kwarg `RNAP_recruitment_sigma_dependence_threshold` (default `-0.25`) and `s` is the optional kwarg `RNAP_recruitment_sigma_dependence_slope` (default `0.1`, must be positive, otherwise `ValueError`). In `'constant'` mode these kwargs are ignored with a warning. See [User Guide → Genomic setup](../user-guide/genomic-setup.md#rnap-recruitment-modes).

Eukaryotic kwargs: `per_nucleosome_DNA_length` (bp, default 147), `nucleosome_linker_length` (bp, default 30), `nucleosomes_are_steric_barriers_to_RNAPs` (bool, default `True`), `nucleosomes_can_be_displaced_at_TSS_by_RNAP` (bool, default `False`), `nucleosome_count` (int, override the auto-computed count), `nucleosome_on_rate_func` (callable `(L, σ) → factor`), `nucleosome_off_rate_func` (callable `(L, σ, binding_position) → factor`), `fully_explicit_nucleosome_dynamics` (bool, default `False`). When `fully_explicit_nucleosome_dynamics` is `False`, `nucleosome_off_rate_func` is replaced by a built-in function returning `1.0` inside a gene body and `0.0` outside (see `is_nucleosome_within_gene_body`); any supplied off-rate function is ignored with a warning. Set it `True` to keep a custom off-rate function.

### `get_total_nucleosome_count() -> int`

Returns 0 for prokaryotic, otherwise either the user-supplied `nucleosome_count` or the count obtained by densely tiling `clamp_left → clamp_right` with `per_nucleosome_DNA_length + nucleosome_linker_length`.

### `is_nucleosome_within_gene_body(nucleosome_position: float) -> bool`

Returns `True` if `nucleosome_position` (nm) falls within any gene's body, where each gene's `[TSS, TSS + gene_length]` window (oriented by `gene_directions`) is padded on both ends by `(per_nucleosome_DNA_length + nucleosome_linker_length) / 2`. Used by the default (non-fully-explicit) nucleosome off-rate function.

### `print_genomic_setup() -> None`

Pretty-print the gene table.

See also: [User guide → Genomic setup](../user-guide/genomic-setup.md).

---

## class `ModelSetup`

```python
ModelSetup(
    w0: float = 1.85,
    chi: float = 0.05,
    eta: float = 0.0005,
    alpha: float = 1.5,
    v0: float = 20.0,
    tau_c: float = 12.0,
    force: float = 1.0,
    kBT: float = 4.1,
    TOP1_k0: float = 11.0,
    TOP1_theta: float = 0.25,
    TOP2_V0: float = 2.6,
    TOP2_k12: float = 2.0,
    RNAP_diameter: float = 15.0,
    generic_binding_protein_diameter: float = 15.0,
    steric_hindrance_constraint_parameter: float = 2.0,
    clamps_status: tuple[str, str] = ('clamped', 'clamped'),
    finite_size_effect_flag: int = 1,
    supercoiling_relaxation_dynamics_mode: str = 'global_overall',
    mRNA_dynamics_mode: int = 0,
    model_observation_event_rate: float = 0.5,
    **kwargs,
)
```

Holds DNA mechanics constants, RNAP coupling constants, topoisomerase rate constants, geometric constants, boundary-condition flags, and the global "what kind of supercoiling relaxation" switch.

`h_dna = 2π / w0` is computed in the constructor.

Required kwargs depending on mode:

| Selected mode | Required kwargs |
|--------------|----------------|
| `'global_overall'`, `'global_per_segment'` | `global_supercoiling_relaxation_rate` |
| `'global_by_type'`, `'per_segment_by_type'` | `local_supercoiling_relaxation_rates` (list `[pos, neg]`) |
| `'topoisomerase_approximated'` | `TOP1_effective_relaxation_rate`, `TOP2_effective_relaxation_rate` |
| `'topoisomerase_based'` | raises `NotImplementedError` |

If `mRNA_dynamics_mode == 1`, `mRNA_degradation_rate` (required), `protein_production_rate` (default `1e4` s⁻¹), and `protein_degradation_rate` (default `1e2` s⁻¹) are accepted. The latter two set the quasi-steady-state protein concentrations $p^* = k_\text{prod} \cdot \text{mRNA} / k_\text{deg}$ used by the regulatory network. If `finite_size_effect_flag == 1`, `finite_size_effect_length` defaults to 340 nm.

See also: [User guide → Model parameters](../user-guide/model-setup.md).

---

## class `BindingProtein`

```python
BindingProtein(
    protein_name: str,
    total_copy_number: int,
    is_steric_barrier_to_RNAPs: bool,
    is_topological_barrier: bool,
    basal_on_rate: float,
    basal_off_rate: float,
    on_rate_func: callable = None,
    off_rate_func: callable = None,
    is_a_nucleosome: bool = False,
    can_be_displaced_at_TSS_by_RNAP: bool = False,
)
```

Description of one DNA-binding species. The aggregated per-segment on-rate is

```
n_unbound × basal_on_rate × segment_length × on_rate_func(L, σ)
```

(if `on_rate_func` is `None`, it defaults to the constant `1`, giving the documented `basal_on_rate × L` form).

The aggregated per-molecule off-rate is

```
basal_off_rate × off_rate_func(L, σ, binding_position)
```

A `is_topological_barrier=True` species must also be `is_steric_barrier_to_RNAPs=True` (enforced at construction).

See also: [User guide → Binding proteins](../user-guide/binding-proteins.md).

---

## class `Model`

```python
Model(
    genomic_setup: GenomicSetup,
    model_setup: ModelSetup,
    binding_proteins: list[BindingProtein] = None,
)
```

Combines `GenomicSetup` and `ModelSetup` and initialises mutable state: `x_dict`, `theta_dict`, `Lk` (single segment spanning the whole DNA), `promoter_status`, `mRNA_counts`, `binding_proteins`, `binding_proteins_positions`. Eukaryotic models have a synthetic `nucleosome` `BindingProtein` prepended automatically.

### `print_model_setup() -> None`

Print the genomic setup followed by the binding-protein table.

---

## class `SimulationSetupAndState`

```python
SimulationSetupAndState(
    simulation_end_mode: int,
    simulation_end_criterion: float | list[int],
    integration_method: str = 'RK23',
    integration_time_resolution: float = 0.1,
    integration_rtol: float = 1.0e-6,
    integration_atol: float = 1.0e-8,
    RNAP_alive_status_check_interval: float = 1.0,
    max_RNAPs_to_recruit: list[int] = None,
    min_interval_between_calls_to_print_at_each_integration_step: float = 0.0,
    max_wall_time: float = 23.0*60.0*60.0,
    Gillespie_random_seed: int = 42,
    everything_else_random_seed: int = 42,
    logging_random_seed: int = 42,
)
```

Termination policy + integrator settings + result accumulators in one object. The constructor no longer takes a `GenomicSetup`; per-gene state is allocated later by `setup_simulation_state` (called automatically by `simulate_dynamics`). `min_interval_between_calls_to_print_at_each_integration_step` throttles `print_at_each_integration_step`: the callback fires only once the simulation clock has advanced by more than this many seconds since the previous call, which is useful for reducing logging volume in long runs. The default of `0.0` calls it at every integration step, matching the previous unconditional behavior. `max_wall_time` caps how many real (wall-clock) seconds a single `simulate_dynamics` call may run for (default 23 hours); if the limit is reached, the loop exits with `simulation_completed` left `False`, so the run can be checkpointed and resumed exactly like a manually interrupted one. `logging_random_seed` seeds a separate RNG (`rng_logging`) used only to subsample calls to `print_at_each_integration_step` via its `fraction_of_steps_to_log` argument; it is independent of the Gillespie and everything-else RNGs, so logging never alters the simulated trajectory.

State attributes (filled during `simulate_dynamics`):

- `RNAPs_finished_transcription[i]`: int
- `RNAP_recruitment_times[i]`, `RNAP_exit_times[i]`, `RNAPs_exit_positions[i]`: lists
- `curr_simulation_time`: float
- `last_event_index`: int — index of the most recently selected Gillespie event; `-1` before any event has occurred
- `last_event_type`: str | None — human-readable label of the most recently dispatched event type, set whether or not the event succeeded; `None` before any event has occurred (see [dispatch table](simulate-dynamics.md#event-dispatch-table) for possible values)
- `last_event_location`: float | str | None — location of the most recent event: a float coordinate on success, `None` if the event failed, `'not_applicable'` for events without a location; `None` before any event has occurred (see [event type and location](simulate-dynamics.md#event-type-and-location))
- `last_time_print_at_each_integration_step_was_called`: float — simulation time of the most recent `print_at_each_integration_step` call; initialized to `-1.0`
- `simulation_completed`: bool

### `setup_simulation_state(genomic_setup) -> None`

Allocates the per-gene result lists (`RNAPs_finished_transcription`, `RNAPs_exit_positions`, `RNAP_recruitment_times`, `RNAP_exit_times`) sized to `len(genomic_setup.gene_names)`, and validates that `simulation_end_criterion` and `max_RNAPs_to_recruit` (if provided) have the matching length and that `simulation_end_event_counts[i] <= max_RNAPs_to_recruit[i]` in event-count mode. Called automatically at the start of `simulate_dynamics`; users normally do not call it directly.

### `update_simulation_end_criterion(new_criterion) -> None`

Changes the termination criterion of an existing (typically loaded) state and clears `simulation_completed`, so the next `simulate_dynamics` call resumes rather than returning early. `new_criterion` is a `float` (seconds) in time mode or a per-gene `list[int]` in event-count mode, matching `simulation_end_mode`.

Validation:

- **Time mode:** raises if the new end time is earlier than `curr_simulation_time`; warns (but allows) if it is earlier than the previous end time.
- **Event mode:** the list length must match the number of genes; each count must not exceed `max_RNAPs_to_recruit[i]` (if set); and at least one gene's new count must exceed its current `RNAPs_finished_transcription[i]` (otherwise the criterion is already satisfied). Reads `RNAPs_finished_transcription`, so the state must already be initialized.

### `calculate_RNAP_transcription_rates(model) -> list[list[float]]`

Per-gene per-RNAP transcription rate (bp/s), computed only for RNAPs that completed transcription. Asserts that the distance covered is at least `gene_length`.

## `save_simulation_state_to_file(model, simulation_setup_and_state, filename) -> None`

Serializes `{'model': model, 'simulation_setup_and_state': simulation_setup_and_state}` to `filename` with `dill` (opened in binary mode). Use this to checkpoint a simulation so it can be resumed or inspected later.

## `load_simulation_state_from_file(filename) -> tuple[Model, SimulationSetupAndState]`

Deserializes a file written by `save_simulation_state_to_file` and returns `(model, simulation_setup_and_state)`. The restored state includes the two random number generators (`rng_Gillespie`, `rng_everything_else`), so a resumed run continues the same random streams. Raises `ValueError` if the saved state was never initialized (i.e. `simulate_dynamics` had not yet run). Calling `simulate_dynamics` on a loaded state whose `simulation_completed` is already `True` returns immediately; use `update_simulation_end_criterion` to extend and resume it.

!!! warning
    `load_simulation_state_from_file` uses `dill`, which can execute arbitrary code while deserializing. Only load files you created or otherwise trust.

See also: [User guide → Running simulations](../user-guide/simulation.md).
