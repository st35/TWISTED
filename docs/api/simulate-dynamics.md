# `simulate_dynamics`

## `simulate_dynamics`

```python
simulate_dynamics(
    model: Model,
    simulation_setup_and_state: SimulationSetupAndState,
    print_at_each_integration_step: Callable | None = None,
    print_at_each_simulation_step: Callable | None = None,
    print_at_end_of_simulation: Callable | None = None,
) -> None
```

The outer Gillespie loop. If `simulation_setup_and_state.simulation_completed` is already `True` (e.g. a state restored via [`load_simulation_state_from_file`](model-setup.md#load_simulation_state_from_filefilename-tuplemodel-simulationsetupandstate)), the function prints `This simulation has finished.` and returns immediately. Otherwise it repeatedly:

1. Builds the state vector from the current `model` dicts.
2. Draws a uniform `p0 ~ U(0, 1)` and calls [`integrate`](model-dynamics.md#integrate) to advance the ODE until the cumulative propensity passes `ln(1/p0)`.
3. Asks [`get_events_rates`](model-dynamics.md#get_events_rates) for the propensity vector and event-block split points.
4. Selects an event index proportional to its current rate via [`select_event_based_on_propensities`](utilities.md#select_event_based_on_propensities). If no event can be selected (all rates zero, or a floating-point rounding miss), a `ValueError` is raised.
5. Dispatches to the appropriate handler.
6. Updates `model` from the state vector.
7. Calls `print_at_each_simulation_step(model, sim)` if provided.
8. Repeats until the termination criterion is met.

When the loop exits, `simulation_completed = True` and `print_at_end_of_simulation(model, sim)` is called.

### Termination

- `simulation_end_mode == 0` (time-based): exit when `curr_simulation_time >= simulation_end_time`.
- `simulation_end_mode == 1` (event-based): exit when `RNAPs_finished_transcription[i] >= simulation_end_event_counts[i]` for every gene `i`.

### Event dispatch table

The selected `event_index` falls into one of the cumulative blocks defined by `events_indices`. The dispatch is, in order:

| Block | Handler action |
|------|---------------|
| 0 — RNAP recruitment (per gene) | TSS steric check; if clear, append RNAP, split host segment, log recruitment time; if blocked by displaceable protein, remove that protein first |
| 1 — Observation event | No state change |
| 2 — Global SC relaxation | Reset every segment's `Lk` (`'global_overall'`) or one length-weighted segment's `Lk` (`'global_per_segment'`); `last_event_type` = `'global_supercoiling_relaxation_overall'` or `'global_supercoiling_relaxation_per_segment'` |
| 3 — By-type SC relaxation | Reset every (`'global_by_type'`) or one length-weighted (`'per_segment_by_type'`) segment of the appropriate sign; `last_event_type` = `'global_supercoiling_relaxation_positive_only'` / `'…_negative_only'` for `'global_by_type'`, or `'per_segment_supercoiling_relaxation_positive_only'` / `'…_negative_only'` for `'per_segment_by_type'` |
| 4 — Topoisomerase-approximated | TOP1 event on a length-weighted segment: if `σ < 0` reset `Lk → Lk₀`; if `σ ≥ 0` with writhe reduce `Lk` by `σ_s·Lk₀` (partial relaxation); if `σ ≥ 0` without writhe reset `Lk → Lk₀`. TOP2 event sets `Lk → Lk₀(1+σ_s)` on a plectonemic length-weighted segment (no effect if writhe-free); `last_event_type` = `'TOP1_supercoiling_relaxation_approximation'` or `'TOP2_supercoiling_relaxation_approximation'` |
| 5 — mRNA degradation (per gene) | Decrement `mRNA_counts[gene]` |
| 6 — Protein binding (per species) | Pick segment by per-segment on-rate weights; sample uniform position inside; if not blocked, append to `binding_proteins_positions`; split segment if topological barrier |
| 7 — Protein unbinding (per species) | Pick a bound molecule by per-molecule off-rate weights; remove from `binding_proteins_positions`; merge segments if topological barrier |
| 8 — Promoter ON (per gene) | Set `promoter_status[gene] = 1`; raises if promoter is already ON |
| 9 — Promoter OFF (per gene) | Set `promoter_status[gene] = 0`; raises if promoter is already OFF |

### Event type and location

After each dispatch, `simulation_setup_and_state.last_event_type` names the event that was selected, **whether or not it succeeded** (e.g. `'RNAP_recruitment'`, `'mRNA_degradation'`, `'<protein_name>_binding'`, `'<protein_name>_unbinding'`, `'promoter_ON'`, etc.). It remains `None` until the first event fires.

`simulation_setup_and_state.last_event_location` records where the event happened:

- a float genomic coordinate if the event succeeded and has a location;
- `None` if the event failed (for example recruitment blocked by steric hindrance, binding blocked, no segment of the required sign, or TOP2 on a writhe-free segment);
- `'not_applicable'` for events that have no location by design.

Before the first event it is `None`.

| Event | `last_event_location` on success |
|-------|----------------------------------|
| RNAP recruitment | `TSSes[gene]` |
| Global SC relaxation, `'global_per_segment'` | Uniform random position inside the chosen segment |
| By-type SC relaxation, `'per_segment_by_type'` | Uniform random position inside the chosen segment |
| TOP1 / TOP2 | Uniform random position inside the chosen segment |
| Protein binding | Binding position |
| Protein unbinding | Position of the removed molecule |
| Observation, `'global_overall'`, `'global_by_type'`, mRNA degradation, promoter ON/OFF | `'not_applicable'` |

Sampling a position inside a segment consumes one draw from `rng_everything_else`.

Each dispatch path may early-exit silently (e.g. recruitment blocked, a TOP2 event picked a writhe-free segment) — these still consume a Gillespie event, keep their `last_event_type`, and have `last_event_location = None`.

See also: [Events and propensities](../user-guide/events-and-propensities.md), [Running simulations](../user-guide/simulation.md).
