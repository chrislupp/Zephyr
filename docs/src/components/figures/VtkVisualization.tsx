import type { ReactNode } from "react";
import { lattice, referenceChord, spanLoading, wakeLengthChords } from "@site/src/data/figures/vtk-visualization";
import LatticePlan from "./LatticePlan";
import { Chart, ColorBar, Pair, Sym, fixed, ice, round, styles as s, type Quad } from "./primitives";

// Figures for examples/vtk-visualization: what the surface-mesh and wake
// products carry, drawn in plan view from the example's own solution.

const ALPHA = (5 * Math.PI) / 180;
const gammaMax = Math.max(...lattice.flatMap((surface) => surface.panels.map((q) => q[8])));

/** Each strip's last panel, and the strip's total circulation, for the wake lines. */
function wakeLines(): { x: number; y: number; gamma: number }[] {
    return lattice.flatMap((surface) =>
        Array.from({ length: surface.ny }, (_, j) => {
            const strip = surface.panels.slice(j * surface.nx, (j + 1) * surface.nx);
            const last: Quad = strip[strip.length - 1];
            const front = (last[0] + last[2]) / 2;
            const back = (last[4] + last[6]) / 2;
            return {
                x: front + 0.25 * (back - front),
                y: (last[1] + last[3]) / 2,
                gamma: strip.reduce((sum, q) => sum + q[8], 0),
            };
        }),
    );
}

export function VtkProductsFigure(): ReactNode {
    const lines = wakeLines();
    const wakeMax = Math.max(...lines.map((line) => line.gamma));
    const length = wakeLengthChords * referenceChord * Math.cos(ALPHA);
    // The wake is drawn for its first 2 m, then broken: at full length it
    // would dwarf the wing.
    const shown = 2;
    const end = 1 + shown;
    return (
        <LatticePlan
            surfaces={lattice.map((surface) => ({ ...surface, fill: (q: Quad) => ice(0.12 + 0.88 * (q[8] / gammaMax)) }))}
            extent={{ u: [-5, 5], v: [0, end + 0.3] }}
            freestreamAt={-4.6}
            margin={[56, 24, 64, 24]}
            ariaLabel={`Plan view of the exported products. The tapered wing's 192 panels are coloured by circulation, strongest toward the leading edge of the inboard strips. From each strip a straight wake line runs ${length.toFixed(2)} m downstream, coloured by the strip's total circulation, which peaks at the centreline and falls to the tips; the drawing breaks it after 2 m.`}
        >
            {(view) => (
                <g>
                    {lines.map((line, i) => {
                        const [x1, y1] = view.at(line.y, line.x);
                        const stroke = ice(0.12 + 0.88 * (line.gamma / wakeMax));
                        return (
                            <g key={i}>
                                <line x1={round(x1)} x2={round(x1)} y1={round(y1)} y2={round(view.v(end))} style={{ stroke, strokeWidth: 1.5 }} />
                                <line x1={round(x1)} x2={round(x1)} y1={round(view.v(end + 0.08))} y2={round(view.v(end + 0.3))} style={{ stroke, strokeWidth: 1.5, strokeDasharray: "2 3" }} />
                            </g>
                        );
                    })}
                    <text className={s.mono} x={view.u(5)} y={view.v(0) - 12} textAnchor="end">
                        surface_mesh.vtu
                    </text>
                    <text className={s.mono} x={view.u(-5)} y={view.v(end + 0.3) + 22}>
                        wake.vtp
                    </text>
                    <text className={s.small} x={view.u(-5) + 70} y={view.v(end + 0.3) + 22}>
                        continues to {wakeLengthChords} reference chords, {(wakeLengthChords * referenceChord).toFixed(1)} m
                    </text>
                    <ColorBar x={view.u(1.5)} y={view.v(end + 0.3) + 12} width={view.u(5) - view.u(1.5)} low="0" high="max" label="Circulation" />
                </g>
            )}
        </LatticePlan>
    );
}

export function VtkSpanwiseFigure(): ReactNode {
    const loading = spanLoading.y.map((y, i) => [y, spanLoading.loading[i]] as [number, number]);
    const local = spanLoading.y.map((y, i) => [y, spanLoading.loading[i] / spanLoading.chord[i]] as [number, number]);
    const x = { min: -5, max: 5, ticks: [-5, -2.5, 0, 2.5, 5], label: "Spanwise position y (m)", format: fixed(1) };
    return (
        <Pair>
            <Chart
                ariaLabel="SpanLoading from spanwise_loads.vtp: c times c_l, highest at the root and falling to zero at the tips."
                width={420}
                height={220}
                left={60}
                x={x}
                y={{ min: 0, max: 0.6, ticks: [0, 0.2, 0.4, 0.6], label: <><tspan fontStyle="italic">c</tspan> · <Sym base="c" sub="ℓ" /> (m)</>, format: fixed(1) }}
                series={[{ points: loading, tone: "ink", markers: "dot", label: "SpanLoading" }]}
            />
            <Chart
                ariaLabel="Local section lift coefficient, SpanLoading divided by chord: close to 0.6 over the inner third of the span and falling over the outer part toward the tips."
                width={420}
                height={220}
                left={60}
                x={x}
                y={{ min: 0, max: 0.8, ticks: [0, 0.2, 0.4, 0.6, 0.8], label: <Sym base="c" sub="ℓ" />, format: fixed(1) }}
                series={[{ points: local, tone: "accent", markers: "ring", label: "SpanLoading ÷ chord" }]}
            />
        </Pair>
    );
}
