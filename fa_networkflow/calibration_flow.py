"""Single-tile min-cost flow with mandatory standard-star and sky quotas."""

import math
import multiprocessing

import networkx as nx
import numpy as np

from network_flow import (
    check_collision_constraints,
    extract_assigned_targets_from_flow,
    opts_fun,
)


SOURCE_NODES = ("source", "standard_source", "sky_source")
PRIORITY_SCALE = 1_000_000_000
SUBPRIORITY_SCALE = 1_000


class CalibrationSolveFailed(RuntimeError):
    """Raised when quotas cannot be met or collision repair does not converge."""


def calibration_quotas(n_fibers, standard_fraction=0.02, sky_fraction=0.08):
    if not 0 <= standard_fraction <= 1 or not 0 <= sky_fraction <= 1:
        raise ValueError("Calibration fractions must be between zero and one")
    if standard_fraction + sky_fraction > 1:
        raise ValueError("Calibration fractions cannot exceed the full fiber budget")
    return (
        int(math.ceil(n_fibers * standard_fraction)),
        int(math.ceil(n_fibers * sky_fraction)),
    )


def build_calibration_graph(
    tile_id,
    targets_by_fiber,
    galaxy_ids,
    standard_ids,
    sky_ids,
    galaxy_priority,
    galaxy_subpriority,
    n_standard,
    n_sky,
    forbidden_assignments=None,
):
    forbidden_assignments = forbidden_assignments or set()
    galaxy_ids = [int(t) for t in galaxy_ids]
    standard_ids = [int(t) for t in standard_ids]
    sky_ids = [int(t) for t in sky_ids]
    if len(set(galaxy_ids) & set(standard_ids)) or len(set(galaxy_ids) & set(sky_ids)):
        raise ValueError("Galaxy and calibration TARGETID values must be disjoint")
    if len(set(standard_ids) & set(sky_ids)):
        raise ValueError("Standard-star and sky TARGETID values must be disjoint")

    priority = {
        int(t): float(p) for t, p in zip(galaxy_ids, galaxy_priority)
    }
    subpriority = {
        int(t): float(p) for t, p in zip(galaxy_ids, galaxy_subpriority)
    }
    n_galaxies = len(galaxy_ids)
    total_flow = n_galaxies + n_standard + n_sky
    graph = nx.DiGraph()
    graph.add_node("source", demand=-n_galaxies)
    graph.add_node("standard_source", demand=-n_standard)
    graph.add_node("sky_source", demand=-n_sky)
    graph.add_node("sink", demand=total_flow)
    graph.add_edge("source", "sink", capacity=n_galaxies, weight=0)

    for target_id in galaxy_ids:
        graph.add_node(f"t_{target_id}", demand=0)
        graph.add_edge("source", f"t_{target_id}", capacity=1, weight=0)
    for target_id in standard_ids:
        graph.add_node(f"t_{target_id}", demand=0)
        graph.add_edge("standard_source", f"t_{target_id}", capacity=1, weight=0)
    for target_id in sky_ids:
        graph.add_node(f"t_{target_id}", demand=0)
        graph.add_edge("sky_source", f"t_{target_id}", capacity=1, weight=0)

    galaxy_set = set(galaxy_ids)
    for fiber_id, target_list in targets_by_fiber.items():
        fiber_in = f"{tile_id}_{fiber_id}"
        fiber_out = f"{fiber_in}_out"
        graph.add_node(fiber_in, demand=0)
        graph.add_node(fiber_out, demand=0)
        graph.add_edge(fiber_in, fiber_out, capacity=1, weight=0)
        graph.add_edge(fiber_out, "sink", capacity=1, weight=0)
        for target_id in target_list:
            target_id = int(target_id)
            if (tile_id, fiber_id, target_id) in forbidden_assignments:
                continue
            if target_id in galaxy_set:
                weight = -int(round(PRIORITY_SCALE * priority[target_id]))
                weight -= int(round(SUBPRIORITY_SCALE * subpriority[target_id]))
            else:
                weight = 0
            graph.add_edge(
                f"t_{target_id}", fiber_in, capacity=1, weight=weight
            )
    return graph


def _solve_graph(graph):
    try:
        flow = nx.min_cost_flow(graph)
    except (nx.NetworkXUnfeasible, nx.NetworkXError):
        return None, None
    return flow, nx.min_cost_flow_cost(graph)


def _candidate_options(violations, target_to_fiber):
    per_violation = [opts_fun(v, target_to_fiber) for v in violations]
    unique = list(dict.fromkeys(opt for options in per_violation for opt in options))
    return per_violation, unique


def _limit_options(options, per_violation, priority, max_eval_options):
    if max_eval_options is None or len(options) <= max_eval_options:
        return options
    ordered = sorted(options, key=lambda opt: priority.get(int(opt[2]), 0.0))
    selected = []
    seen = set()
    for violation_options in per_violation:
        if not violation_options:
            continue
        best = min(
            violation_options,
            key=lambda opt: priority.get(int(opt[2]), 0.0),
        )
        if best not in seen:
            selected.append(best)
            seen.add(best)
    for opt in ordered:
        if len(selected) >= max_eval_options:
            break
        if opt not in seen:
            selected.append(opt)
            seen.add(opt)
    return selected[:max_eval_options]


def _eval_calibration_option(args):
    """Evaluate one candidate forbidden assignment for the calibration solver."""
    (
        tile_id,
        targets_by_fiber,
        galaxy_ids,
        standard_ids,
        sky_ids,
        galaxy_priority,
        galaxy_subpriority,
        n_standard,
        n_sky,
        forbidden,
        opt,
    ) = args
    trial_graph = build_calibration_graph(
        tile_id,
        targets_by_fiber,
        galaxy_ids,
        standard_ids,
        sky_ids,
        galaxy_priority,
        galaxy_subpriority,
        n_standard,
        n_sky,
        forbidden | {opt},
    )
    _, trial_cost = _solve_graph(trial_graph)
    return opt, trial_cost


def solve_single_tile_with_calibration(
    tile_id,
    targets_by_fiber,
    galaxy_ids,
    standard_ids,
    sky_ids,
    galaxy_priority,
    galaxy_subpriority,
    collision_constraints,
    target_positions,
    n_standard,
    n_sky,
    max_iterations=10,
    max_eval_options=8,
    eval_workers=1,
):
    galaxy_ids = np.asarray(galaxy_ids, dtype=np.int64)
    standard_ids = np.asarray(standard_ids, dtype=np.int64)
    sky_ids = np.asarray(sky_ids, dtype=np.int64)
    all_ids = np.concatenate((galaxy_ids, standard_ids, sky_ids))
    reachable_ids = {
        int(target_id)
        for target_list in targets_by_fiber.values()
        for target_id in target_list
    }
    for class_name, class_ids, required in (
        ("standard", standard_ids, n_standard),
        ("sky", sky_ids, n_sky),
    ):
        reachable = sum(int(t) in reachable_ids for t in class_ids)
        if reachable < required:
            raise CalibrationSolveFailed(
                f"Tile {tile_id}: only {reachable} reachable {class_name} targets; "
                f"require {required}"
            )

    priority = {
        int(t): float(p) for t, p in zip(galaxy_ids, galaxy_priority)
    }
    forbidden = set()
    last_violations = []
    for iteration in range(max_iterations):
        graph = build_calibration_graph(
            tile_id,
            targets_by_fiber,
            galaxy_ids,
            standard_ids,
            sky_ids,
            galaxy_priority,
            galaxy_subpriority,
            n_standard,
            n_sky,
            forbidden,
        )
        flow, cost = _solve_graph(graph)
        if flow is None:
            raise CalibrationSolveFailed(
                f"Tile {tile_id}: no feasible flow for the calibration quotas"
            )
        _, target_to_fiber = extract_assigned_targets_from_flow(
            all_ids, flow, source_nodes=SOURCE_NODES
        )
        n_standard_assigned = sum(t in target_to_fiber for t in standard_ids)
        n_sky_assigned = sum(t in target_to_fiber for t in sky_ids)
        if n_standard_assigned != n_standard or n_sky_assigned != n_sky:
            raise CalibrationSolveFailed(
                f"Tile {tile_id}: quota accounting failure "
                f"({n_standard_assigned}/{n_standard} standards, "
                f"{n_sky_assigned}/{n_sky} skies)"
            )
        violations = check_collision_constraints(
            flow,
            all_ids,
            collision_constraints,
            target_positions,
            source_nodes=SOURCE_NODES,
        )
        if not violations:
            return flow, cost, forbidden, len(target_to_fiber), len(set(target_to_fiber.values()))
        last_violations = violations
        per_violation, options = _candidate_options(violations, target_to_fiber)
        options = _limit_options(options, per_violation, priority, max_eval_options)
        print(
            f"  Calibration iteration {iteration + 1}/{max_iterations}: "
            f"violations={len(violations)}, evaluating={len(options)}",
            flush=True,
        )
        eval_args = (
            tile_id,
            targets_by_fiber,
            galaxy_ids,
            standard_ids,
            sky_ids,
            galaxy_priority,
            galaxy_subpriority,
            n_standard,
            n_sky,
            forbidden,
        )
        tasks = [(eval_args + (opt,)) for opt in options]
        trial_costs = {}
        if eval_workers <= 1 or len(tasks) <= 1:
            for task in tasks:
                opt, trial_cost = _eval_calibration_option(task)
                if trial_cost is not None:
                    trial_costs[opt] = trial_cost
        else:
            with multiprocessing.Pool(processes=min(eval_workers, len(tasks))) as pool:
                for opt, trial_cost in pool.map(_eval_calibration_option, tasks):
                    if trial_cost is not None:
                        trial_costs[opt] = trial_cost
        new_forbidden = set()
        for violation_options in per_violation:
            feasible = [opt for opt in violation_options if opt in trial_costs]
            if feasible:
                new_forbidden.add(min(feasible, key=trial_costs.get))
        if not new_forbidden:
            break
        combined_graph = build_calibration_graph(
            tile_id,
            targets_by_fiber,
            galaxy_ids,
            standard_ids,
            sky_ids,
            galaxy_priority,
            galaxy_subpriority,
            n_standard,
            n_sky,
            forbidden | new_forbidden,
        )
        _, combined_cost = _solve_graph(combined_graph)
        if combined_cost is not None:
            forbidden.update(new_forbidden)
        else:
            forbidden.add(min(trial_costs, key=trial_costs.get))
    raise CalibrationSolveFailed(
        f"Tile {tile_id}: {len(last_violations)} collisions remain after "
        f"{max_iterations} quota-preserving repair iterations"
    )
