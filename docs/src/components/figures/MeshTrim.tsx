import type { ReactNode } from "react";
import { momentReference, solution, surfaces, sweep } from "@site/src/data/figures/mesh-trim";
import LatticePlan, { PointMark } from "./LatticePlan";
import { Arrow, Chart, Drawing, Pair, Sym, meshQuads, node, round, styles as s } from "./primitives";

// Figures for examples/mesh-trim, from the example's own case.

const [wing, tail] = surfaces;
const HINGE = 1.2;
/** Plan-view outline of the elevator: hinge line at node coordinate 1.2, out to the trailing edge. */
const elevatorRegion = (sign: number): [number, number][] => {
    const at = (j: number, row: number) => {
        const lower = node(tail, Math.floor(row), j);
        const upper = node(tail, Math.min(tail.nx, Math.floor(row) + 1), j);
        const f = row - Math.floor(row);
        return [sign * (lower[1] + f * (upper[1] - lower[1])), lower[0] + f * (upper[0] - lower[0])] as [number, number];
    };
    const stations = Array.from({ length: tail.ny + 1 }, (_, j) => j);
    return [...stations.map((j) => at(j, HINGE)), ...stations.reverse().map((j) => at(j, tail.nx))];
};

/** Plan view of both meshes, and a side view with the two balanced loads. */
export function MeshTrimSetupFigure(): ReactNode {
    const tailSurfaces = [meshQuads(tail), meshQuads(tail, true)].map((panels) => ({ nx: tail.nx, ny: tail.ny, panels }));
    const wingSurfaces = [meshQuads(wing), meshQuads(wing, true)].map((panels) => ({ nx: wing.nx, ny: wing.ny, panels }));
    const hingeX = node(tail, 1, 0)[0] + (HINGE - 1) * (node(tail, 2, 0)[0] - node(tail, 1, 0)[0]);
    return (
        <Pair>
            <LatticePlan
                width={420}
                surfaces={[...wingSurfaces, ...tailSurfaces]}
                freestreamAt={-2.6}
                margin={[56, 16, 30, 16]}
                ariaLabel="Plan view of the two direct meshes, each 2 by 3 panels per half and mirrored: a 6 m by 1 m wing and, 3 m aft, a 2.6 m by 0.65 m tail whose aft panels, behind a hinge at node coordinate 1.2, form the elevator. The moment reference point is on the centreline at x = 0.3 m."
            >
                {(view) => (
                    <g>
                        {[1, -1].map((sign) => (
                            <polygon key={sign} className={s.highlight} points={elevatorRegion(sign).map(([y, x]) => view.at(y, x).map(round).join(",")).join(" ")} />
                        ))}
                        <PointMark view={view} x={momentReference} y={0} label="x = 0.3 m" />
                        <text className={s.small} x={view.u(3)} y={view.v(1) + 18} textAnchor="end">
                            wing · 2 × 3 panels per half
                        </text>
                        <text className={s.accentText} x={view.u(1.3) + 10} y={view.v(hingeX) + 5}>
                            elevator
                        </text>
                    </g>
                )}
            </LatticePlan>
            <Drawing width={420} u={[-0.4, 3.9]} v={[-1, 1]} margin={[16, 16, 16, 16]} ariaLabel="Side view: the wing and tail chord lines, with the aerodynamic vertical force of +1200 N pointing up and the prescribed external force of −1200 N pointing down, both at the moment reference point, and the pitching moment about that point driven to zero.">
                {(view) => {
                    const [rx, rz] = view.at(momentReference, 0);
                    return (
                        <g>
                            <line className={s.outline} style={{ strokeWidth: 2.5 }} x1={view.u(0)} x2={view.u(1)} y1={rz} y2={rz} />
                            <line className={s.outline} style={{ strokeWidth: 2.5 }} x1={view.u(3)} x2={view.u(hingeX)} y1={rz} y2={rz} />
                            <line className={s.accent} style={{ strokeWidth: 3 }} x1={view.u(hingeX)} x2={view.u(3.65)} y1={rz} y2={rz} />
                            <Arrow x1={rx} y1={rz - 6} x2={rx} y2={view.v(-0.9)} className={s.accent} />
                            <text className={s.accentText} x={rx + 12} y={view.v(-0.72)}>
                                aerodynamic <Sym base="F" sub="z" /> = +{solution.fz.toFixed(0)} N
                            </text>
                            <Arrow x1={rx} y1={rz + 6} x2={rx} y2={view.v(0.9)} className={s.ink} />
                            <text className={s.strong} x={rx + 12} y={view.v(0.8)}>
                                external <Sym base="F" sub="z" /> = {"\u2212"}1200 N
                            </text>
                            <path className={s.muted} d={`M${round(rx - 16)},${round(rz)} A 16 16 0 1 0 ${round(rx)},${round(rz - 16)}`} />
                            <circle className={`${s.ink} ${s.surfaceFill}`} cx={rx} cy={rz} r={4} />
                            <text className={s.label} x={rx - 22} y={rz + 26} textAnchor="end">
                                <Sym base="M" sub="y" /> = 0
                            </text>
                            <text className={s.label} x={view.u(0.75)} y={rz + 22} textAnchor="middle">
                                wing
                            </text>
                            <text className={s.label} x={view.u(3.3)} y={rz + 22} textAnchor="middle">
                                tail
                            </text>
                            <text className={s.accentText} x={view.u(3.52)} y={rz - 12} textAnchor="middle">
                                elevator
                            </text>
                        </g>
                    );
                }}
            </Drawing>
        </Pair>
    );
}

/** Trimmed states re-solved across external loads, with the computed tangents. */
export function MeshTrimSweepFigure(): ReactNode {
    const x = { min: -1800, max: -600, ticks: [-1800, -1500, -1200, -900, -600], label: <>external <Sym base="F" sub="z" /> (N)</>, format: (v: number) => (v < 0 ? `−${-v}` : String(v)) };
    const tangent = (slope: number, value: number): [number, number][] =>
        [-1800, -600].map((f) => [f, value + slope * (f - solution.externalFz)] as [number, number]);
    const panel = (key: "alpha" | "elevator", slope: number, value: number, y: { min: number; max: number; ticks: number[] }, label: ReactNode) => (
        <Chart
            ariaLabel={`Trimmed ${key} in radians against the external vertical load, re-solved at 13 loads from −600 to −1800 N, with the tangent at −1200 N whose slope compute_partials returns.`}
            width={420}
            height={230}
            left={68}
            x={x}
            y={{ ...y, label, format: (v: number) => v.toFixed(2).replace("-", "−") }}
            series={[
                { points: sweep.externalFz.map((f, i) => [f, sweep[key][i]] as [number, number]), tone: "ink", line: false, markers: "dot", label: "re-solved trim" },
                { points: tangent(slope, value), tone: "accent", dash: "dashed", label: "tangent from partials" },
            ]}
            legendColumns={2}
            overlay={(p) => <circle className={`${s.accent} ${s.surfaceFill}`} cx={p.x(solution.externalFz)} cy={p.y(value)} r={6} />}
        />
    );
    return (
        <Pair>
            {panel("alpha", solution.dAlphaDFz, solution.alpha, { min: 0.02, max: 0.1, ticks: [0.02, 0.04, 0.06, 0.08, 0.1] }, "α (rad)")}
            {panel("elevator", solution.dElevatorDFz, solution.elevator, { min: -0.1, max: -0.02, ticks: [-0.1, -0.08, -0.06, -0.04, -0.02] }, <Sym base="δ" sub="e" italic={false} />)}
        </Pair>
    );
}
