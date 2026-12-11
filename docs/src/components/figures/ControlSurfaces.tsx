import type { ReactNode } from "react";
import { flap, loading, mesh, nodeCotangent } from "@site/src/data/figures/control-surfaces";
import LatticePlan from "./LatticePlan";
import { Chart, Drawing, Sym, fixed, meshQuads, node, round, styles as s, type Quad } from "./primitives";

// Figures for examples/control-surfaces, from the example's own case.

const isFlap = (index: number): boolean => {
    const j = Math.floor(index / mesh.nx);
    const i = index % mesh.nx;
    return j >= flap.spanStart && j < flap.spanEnd && i >= flap.hinge;
};

const halves = [meshQuads(mesh), meshQuads(mesh, true)];

/** Plan view with the flap panels and hinge, and an exaggerated front view of the bend. */
export function ControlMeshFigure(): ReactNode {
    const exaggeration = 5;
    const tipZ = node(mesh, mesh.nx, mesh.ny)[2];
    return (
        <div>
            <LatticePlan
                surfaces={halves.map((panels) => ({ nx: mesh.nx, ny: mesh.ny, panels, highlight: (_: Quad, index: number) => isFlap(index) }))}
                freestreamAt={-2.8}
                margin={[56, 24, 30, 24]}
                ariaLabel="Plan view of the 4 by 6 panel wing mesh and its mirror image, 6 m span and 1 m chord. The flap covers the last chordwise row of panels on strips 1 to 5 of each half, behind a hinge on node row 3, leaving the innermost strip of each half undeflected."
            >
                {(view) => {
                    const hinge = Array.from({ length: flap.spanEnd - flap.spanStart + 1 }, (_, k) => node(mesh, flap.hinge, flap.spanStart + k));
                    return (
                        <g>
                            {[1, -1].map((sign) => (
                                <polyline
                                    key={sign}
                                    className={s.accent}
                                    points={hinge.map((n) => view.at(sign * n[1], n[0]).map(round).join(",")).join(" ")}
                                />
                            ))}
                            <text className={s.accentText} x={view.u(1.75)} y={view.v(1) + 22} textAnchor="middle">
                                flap · hinge on node row {flap.hinge} of {mesh.nx}
                            </text>
                            <text className={s.small} x={view.u(0)} y={view.v(0) - 10} textAnchor="middle">
                                y = 0
                            </text>
                        </g>
                    );
                }}
            </LatticePlan>
            <Drawing
                u={[-3, 3]}
                v={[-tipZ * 1.05 * exaggeration, 0.02]}
                margin={[30, 24, 34, 24]}
                ariaLabel="Front view of the trailing edge with the vertical scale exaggerated five times: the trailing edge bends up quadratically to 0.13 m at each tip."
            >
                {(view) => {
                    const edge = Array.from({ length: mesh.ny + 1 }, (_, j) => node(mesh, mesh.nx, j));
                    const pts = [...edge.slice().reverse().map((n) => [-n[1], n[2]]), ...edge.slice(1).map((n) => [n[1], n[2]])];
                    return (
                        <g>
                            <line className={`${s.faint} ${s.dashed}`} x1={view.u(-3)} x2={view.u(3)} y1={view.v(0)} y2={view.v(0)} />
                            <polyline className={s.outline} points={pts.map(([y, z]) => view.at(y, -z * exaggeration).map(round).join(",")).join(" ")} />
                            {pts.map(([y, z], i) => (
                                <circle key={i} className={s.inkFill} cx={view.u(y)} cy={view.v(-z * exaggeration)} r={2.5} />
                            ))}
                            <text className={s.label} x={view.u(3)} y={view.v(-tipZ * exaggeration) - 10} textAnchor="end">
                                z = {tipZ.toFixed(2)} m at the tip
                            </text>
                            <text className={s.small} x={view.u(0)} y={view.v(0) + 24} textAnchor="middle">
                                front view, vertical scale × {exaggeration}
                            </text>
                        </g>
                    );
                }}
            </Drawing>
        </div>
    );
}

export function ControlLoadingFigure(): ReactNode {
    const series = (entry: typeof loading.deflected) => entry.loading.y.map((y, i) => [y, entry.loading.loading[i]] as [number, number]);
    return (
        <Chart
            ariaLabel={`Spanwise loading at 4 degrees alpha with the flap at 0 and at 5 degrees. The flap raises the loading over strips 1 to 5 of each half, lifting C_L from ${loading.undeflected.lift.toFixed(3)} to ${loading.deflected.lift.toFixed(3)}; the innermost strips, which carry no flap, gain less and leave a dip at the centreline.`}
            height={220}
            x={{ min: -3, max: 3, ticks: [-3, -2, -1, 0, 1, 2, 3], label: "Spanwise position y (m)", format: fixed(0) }}
            y={{ min: 0, max: 0.6, ticks: [0, 0.2, 0.4, 0.6], label: <><tspan fontStyle="italic">c</tspan> · <Sym base="c" sub="ℓ" /> (m)</>, format: fixed(1) }}
            series={[
                { points: series(loading.undeflected), tone: "muted", markers: "ring", label: <>flap 0°, <Sym base="C" sub="L" /> = {loading.undeflected.lift.toFixed(3)}</> },
                { points: series(loading.deflected), tone: "accent", markers: "dot", label: <>flap 5°, <Sym base="C" sub="L" /> = {loading.deflected.lift.toFixed(3)}</> },
            ]}
            legendColumns={2}
        />
    );
}

/** The z component of the strip-load adjoint's node cotangents, on the stored half. */
export function ControlAdjointFigure(): ReactNode {
    const maxAbs = Math.max(...nodeCotangent.z.map(Math.abs));
    return (
        <LatticePlan
            surfaces={[{ nx: mesh.nx, ny: mesh.ny, panels: meshQuads(mesh), highlight: (_: Quad, index: number) => isFlap(index) }]}
            margin={[56, 24, 60, 24]}
            maxHeight={300}
            freestreamAt={0.2}
            ariaLabel="Node cotangents of the summed vertical strip force with respect to each node's z coordinate, on the stored half of the mesh. Raising a hinge-row node increases the force, about 6.4 per metre at most; raising a trailing-edge node decreases it, by up to 11 per metre. Leading-edge and mid-chord nodes matter much less, and every row tapers off at the tip."
        >
            {(view) => (
                <g>
                    {mesh.nodes.map((n, k) => {
                        const value = nodeCotangent.z[k];
                        const r = 2 + 12 * Math.sqrt(Math.abs(value) / maxAbs);
                        const [cx, cy] = view.at(n[1], n[0]);
                        return value >= 0 ? (
                            <circle key={k} className={s.accentFill} cx={cx} cy={cy} r={r} opacity={0.85} />
                        ) : (
                            <circle key={k} className={`${s.ink} ${s.surfaceFill}`} cx={cx} cy={cy} r={r} />
                        );
                    })}
                    <text className={s.small} x={view.u(0)} y={view.v(0) - 16} textAnchor="middle">
                        y = 0
                    </text>
                    <text className={s.small} x={view.u(3)} y={view.v(0) - 16} textAnchor="middle">
                        tip
                    </text>
                    <g transform={`translate(${view.u(0)}, ${view.v(1) + 34})`}>
                        <circle className={s.accentFill} cx={6} cy={0} r={7} />
                        <text className={s.label} x={20} y={4.5}>
                            raising the node adds vertical force
                        </text>
                        <circle className={`${s.ink} ${s.surfaceFill}`} cx={286} cy={0} r={7} />
                        <text className={s.label} x={300} y={4.5}>
                            raising it removes force
                        </text>
                    </g>
                </g>
            )}
        </LatticePlan>
    );
}
