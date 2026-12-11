import type { ReactNode } from "react";
// The recorded run committed with the example, read as is.
import results from "../../../../examples/trim_optimization_results.json";
import { Arrow, Box, Chart, Drawing, Pair, styles as s } from "./primitives";

// Figures for examples/philote-optimization.

/** Who talks to whom, and what crosses each boundary. */
export function PhiloteSystemFigure(): ReactNode {
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 250"
            role="img"
            aria-label="The three processes. SciPy's SLSQP in trim_optimization.py sends the two design variables as a JSON line to the Rust bridge, which sends them over gRPC to the Philote VLM server. Inside the server, Zephyr solves the trim for alpha and elevator and the aerodynamics, and returns functions and analytical gradients, which the bridge combines with the weight and area model into the objective, its gradient and the trim states sent back to the optimizer."
        >
            <Box x={0} y={40} width={170} height={70} title="SLSQP optimizer" detail="Python · SciPy" />
            <Box x={235} y={40} width={170} height={70} title="bridge" detail="Rust · JSON to gRPC" />
            <Box x={470} y={40} width={170} height={70} title="Zephyr discipline" detail="Rust · Philote server" tone="accent" />

            <Arrow x1={170} y1={62} x2={233} y2={62} />
            <Arrow x1={235} y1={88} x2={172} y2={88} className={s.connectorAccent} />
            <text className={s.small} x={202} y={30} textAnchor="middle">
                JSON lines
            </text>
            <Arrow x1={405} y1={62} x2={468} y2={62} />
            <Arrow x1={470} y1={88} x2={407} y2={88} className={s.connectorAccent} />
            <text className={s.small} x={437} y={30} textAnchor="middle">
                gRPC
            </text>

            <text className={s.label} x={0} y={140}>
                sends
            </text>
            <text className={s.mono} x={0} y={160}>
                halfspan, tail chord
            </text>
            <text className={s.label} x={0} y={190}>
                receives
            </text>
            <text className={s.monoStrong} x={0} y={210}>
                objective, gradient,
            </text>
            <text className={s.monoStrong} x={0} y={228}>
                alpha, elevator
            </text>

            <text className={s.label} x={235} y={140}>
                adds weight and area cost
            </text>
            <text className={s.label} x={235} y={160}>
                chains the gradients
            </text>

            <rect className={s.boxQuiet} x={470} y={126} width={170} height={110} rx={6} />
            <text className={s.strong} x={482} y={148}>
                trim, every evaluation
            </text>
            <text className={s.mono} x={482} y={170}>
                Fz + Fz_ext = 0
            </text>
            <text className={s.mono} x={482} y={190}>
                My = 0
            </text>
            <text className={s.small} x={482} y={214}>
                for alpha and elevator
            </text>
        </svg>
    );
}

const TAIL_X = 3;
const TAIL_HALFSPAN = 1.3;

/** Initial and optimized planforms, both halves, at one scale. */
export function PhilotePlanformFigure(): ReactNode {
    const [span0, tail0] = results.initial.design;
    const [span1, tail1] = results.final.design;
    const rect = (halfspan: number, x: number, chord: number) =>
        [
            [-halfspan, x],
            [halfspan, x],
            [halfspan, x + chord],
            [-halfspan, x + chord],
        ] as [number, number][];
    return (
        <Drawing
            u={[-4, 4]}
            v={[0, TAIL_X + 0.65]}
            margin={[30, 24, 48, 24]}
            ariaLabel={`Plan view of the initial and optimized designs. The wing keeps its 1 m chord and shrinks from a ${span0} m to a ${span1.toFixed(2)} m halfspan; the tail keeps its 1.3 m halfspan 3 m aft and its chord drops from ${tail0} m to its ${tail1.toFixed(2)} m lower bound.`}
        >
            {(view) => {
                const poly = (points: [number, number][]) => points.map(([u, v]) => view.at(u, v).join(",")).join(" ");
                return (
                    <g>
                        <polygon className={`${s.faint} ${s.dashed}`} points={poly(rect(span0, 0, 1))} />
                        <polygon className={`${s.faint} ${s.dashed}`} points={poly(rect(TAIL_HALFSPAN, TAIL_X, tail0))} />
                        <polygon className={s.highlight} points={poly(rect(span1, 0, 1))} />
                        <polygon className={s.highlight} points={poly(rect(TAIL_HALFSPAN, TAIL_X, tail1))} />
                        <text className={s.label} x={view.u(4)} y={view.v(1) + 20} textAnchor="end">
                            initial halfspan {span0} m
                        </text>
                        <text className={s.accentText} x={view.u(span1)} y={view.v(0) - 10} textAnchor="end">
                            optimized {span1.toFixed(2)} m
                        </text>
                        <text className={s.label} x={view.u(TAIL_HALFSPAN) + 12} y={view.v(TAIL_X + tail0) - 2}>
                            tail chord {tail0} m
                        </text>
                        <text className={s.accentText} x={view.u(TAIL_HALFSPAN) + 12} y={view.v(TAIL_X + tail1 / 2) - 8}>
                            {tail1.toFixed(2)} m, at its bound
                        </text>
                        <line className={s.faint} x1={view.u(-4)} x2={view.u(4)} y1={view.v(TAIL_X + 0.65) + 30} y2={view.v(TAIL_X + 0.65) + 30} />
                        <text className={s.small} x={view.u(0)} y={view.v(TAIL_X + 0.65) + 46} textAnchor="middle">
                            dashed: initial design · shaded: optimized
                        </text>
                    </g>
                );
            }}
        </Drawing>
    );
}

/** Objective and design variables at each SLSQP iteration. */
export function PhiloteHistoryFigure(): ReactNode {
    const steps = [results.initial, ...results.history];
    const objective = steps.map((step, i) => [i, step.objective] as [number, number]);
    const span = steps.map((step, i) => [i, step.design[0]] as [number, number]);
    const tail = steps.map((step, i) => [i, step.design[1]] as [number, number]);
    const x = { min: 0, max: steps.length - 1, ticks: steps.map((_, i) => i), label: "SLSQP iteration" };
    return (
        <Pair>
            <Chart
                ariaLabel={`Objective at each iteration, from ${results.initial.objective.toFixed(2)} N to ${results.final.objective.toFixed(2)} N, most of the drop in the first iteration.`}
                width={420}
                height={220}
                left={60}
                x={x}
                y={{ min: 27, max: 33, ticks: [27, 29, 31, 33], label: "objective (N)" }}
                series={[{ points: objective, tone: "ink", markers: "dot", label: "objective" }]}
            />
            <Chart
                ariaLabel="Design variables at each iteration: the tail chord drops to its 0.3 m lower bound in the first step, and the wing halfspan settles from 4 m to 3.30 m by the fifth."
                width={420}
                height={220}
                left={60}
                x={x}
                y={{ min: 0, max: 4.5, ticks: [0, 1, 2, 3, 4], label: "length (m)" }}
                series={[
                    { points: span, tone: "accent", markers: "dot", label: "wing halfspan" },
                    { points: tail, tone: "muted", markers: "ring", label: "tail chord" },
                ]}
                legendColumns={2}
            />
        </Pair>
    );
}

