import type { ReactNode } from "react";
import { lattice, momentReference, sweep, tailLoading, trim, wingLoading } from "@site/src/data/figures/trim-flight";
import LatticePlan, { PointMark } from "./LatticePlan";
import { Chart, Pair, Sym, fixed, styles as s } from "./primitives";

// Figures for examples/trim-flight, from the example's own case.

export function TrimAircraftFigure(): ReactNode {
    const [wing, tail] = lattice;
    return (
        <LatticePlan
            surfaces={[wing, tail]}
            freestreamAt={-4.2}
            margin={[56, 24, 24, 24]}
            ariaLabel="Plan view of the wing-tail aircraft: a 10 m by 1.5 m rectangular wing with 5 by 16 panels, and 4 m behind its leading edge a 3 m tail tapered from a 0.6 m root chord to 0.4 m tips, with 3 by 8 panels. The moment reference point sits on the centreline at x = 0.375 m, the wing quarter chord."
        >
            {(view) => (
                <g>
                    <PointMark view={view} x={momentReference} y={0} label="moment reference, x = 0.375 m" />
                    <text className={s.label} x={view.u(5)} y={view.v(1.5) + 20} textAnchor="end">
                        wing · 10 m × 1.5 m · 5 × 16 panels
                    </text>
                    <text className={s.label} x={view.u(1.5) + 14} y={view.v(4.3)}>
                        tail · 3 m span · 3 × 8 panels
                    </text>
                </g>
            )}
        </LatticePlan>
    );
}

export function TrimSolutionFigure(): ReactNode {
    const lift = sweep.alpha.map((a, i) => [a, sweep.lift[i]] as [number, number]);
    const pitch = sweep.alpha.map((a, i) => [a, sweep.pitch[i]] as [number, number]);
    const x = { min: -2, max: 10, ticks: [-2, 0, 2, 4, 6, 8, 10], label: "Angle of attack α (deg)" };
    return (
        <Pair>
            <Chart
                ariaLabel={`Lift coefficient against angle of attack. The trim solve finds the angle where it crosses the target of 0.5: ${trim.alpha.toFixed(2)} degrees.`}
                width={420}
                height={250}
                left={60}
                zero
                x={x}
                y={{ min: -0.2, max: 0.8, ticks: [-0.2, 0, 0.2, 0.4, 0.6, 0.8], label: <Sym base="C" sub="L" />, format: fixed(1) }}
                series={[
                    { points: [[-2, 0.5], [10, 0.5]], tone: "accent", dash: "dashed", label: "target" },
                    { points: lift, tone: "ink", label: "aircraft" },
                ]}
                legendColumns={2}
                overlay={(p) => (
                    <g>
                        <line className={`${s.accent} ${s.dotted}`} x1={p.x(trim.alpha)} x2={p.x(trim.alpha)} y1={p.y(trim.lift)} y2={p.y(-0.2)} />
                        <circle className={s.accentFill} cx={p.x(trim.alpha)} cy={p.y(trim.lift)} r={5} />
                        <text className={s.accentText} x={p.x(trim.alpha) - 8} y={p.y(trim.lift) - 12} textAnchor="end">
                            α = {trim.alpha.toFixed(2)}°
                        </text>
                    </g>
                )}
            />
            <Chart
                ariaLabel={`Pitching moment coefficient against angle of attack, falling linearly. At the trimmed angle it is ${trim.pitch.toFixed(3)}, not zero: lift is trimmed but the aircraft is not balanced in pitch.`}
                width={420}
                height={250}
                left={74}
                zero
                x={x}
                y={{ min: -0.1, max: 0.02, ticks: [-0.1, -0.08, -0.06, -0.04, -0.02, 0, 0.02], label: <Sym base="C" sub="m" />, format: fixed(2) }}
                series={[{ points: pitch, tone: "ink", label: "aircraft" }]}
                legendColumns={2}
                overlay={(p) => (
                    <g>
                        <line className={`${s.accent} ${s.dotted}`} x1={p.x(trim.alpha)} x2={p.x(trim.alpha)} y1={p.y(trim.pitch)} y2={p.y(-0.1)} />
                        <circle className={s.accentFill} cx={p.x(trim.alpha)} cy={p.y(trim.pitch)} r={5} />
                        <text className={s.accentText} x={p.x(trim.alpha) - 10} y={p.y(trim.pitch) + 4} textAnchor="end">
                            {trim.pitch.toFixed(3).replace("-", "−")}
                        </text>
                    </g>
                )}
            />
        </Pair>
    );
}

export function TrimLoadingFigure(): ReactNode {
    const wing = wingLoading.y.map((y, i) => [y, wingLoading.loading[i]] as [number, number]);
    const tail = tailLoading.y.map((y, i) => [y, tailLoading.loading[i]] as [number, number]);
    return (
        <Chart
            ariaLabel="Spanwise loading at the trimmed state. The wing carries most of the lift; the smaller tail, tapered from a 0.6 m root chord to 0.4 m tips, carries a symmetric positive load peaking at the root."
            height={220}
            x={{ min: -5, max: 5, ticks: [-5, -2.5, 0, 2.5, 5], label: "Spanwise position y (m)", format: fixed(1) }}
            y={{ min: 0, max: 1, ticks: [0, 0.25, 0.5, 0.75, 1], label: <><tspan fontStyle="italic">c</tspan> · <Sym base="c" sub="ℓ" /> (m)</>, format: fixed(2) }}
            series={[
                { points: wing, tone: "ink", markers: "dot", label: "wing" },
                { points: tail, tone: "accent", markers: "ring", label: "tail" },
            ]}
            legendColumns={2}
        />
    );
}
