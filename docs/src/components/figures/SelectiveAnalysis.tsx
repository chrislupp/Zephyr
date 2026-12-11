import type { ReactNode } from "react";
import { mesh, work } from "@site/src/data/figures/selective-analysis";
import LatticePlan from "./LatticePlan";
import { meshQuads, styles as s } from "./primitives";

// Figures for examples/selective-analysis, from the example's own case.

export function HalfWingFigure(): ReactNode {
    return (
        <LatticePlan
            surfaces={[
                { nx: mesh.nx, ny: mesh.ny, panels: meshQuads(mesh, true), ghost: true },
                { nx: mesh.nx, ny: mesh.ny, panels: meshQuads(mesh) },
            ]}
            freestreamAt={-4.6}
            margin={[56, 24, 48, 24]}
            ariaLabel="Plan view of the 4 by 16 panel half wing stored for y from 0 to 5 m, drawn solid, and its reflection for y from −5 to 0, drawn dashed. In half-wing mode the reflection contributes influence on the stored half but has no unknowns of its own."
        >
            {(view) => (
                <g>
                    <line className={s.axis} x1={view.u(0)} x2={view.u(0)} y1={view.v(0) - 14} y2={view.v(1) + 14} />
                    <text className={s.strong} x={view.u(2.5)} y={view.v(1) + 24} textAnchor="middle">
                        stored half · {mesh.nx * mesh.ny} unknowns
                    </text>
                    <text className={s.label} x={view.u(-2.5)} y={view.v(1) + 24} textAnchor="middle">
                        reflected image · influence only
                    </text>
                    <text className={s.small} x={view.u(0) + 6} y={view.v(0) - 18}>
                        y = 0
                    </text>
                </g>
            )}
        </LatticePlan>
    );
}

type Counter = keyof typeof work.halfWing;

const ROWS: [Counter, string, (v: number) => string][] = [
    ["unknowns", "unknowns", String],
    ["operatorBytes", "operator memory", (v) => `${Math.round(v / 1024)} KiB`],
    ["influenceEvaluations", "kernel evaluations", (v) => v.toLocaleString("en-US")],
    ["factorizations", "factorizations", String],
    ["adjointSolves", "adjoint solves", String],
    ["nearFieldPanels", "near-field panels", String],
    ["momentPanels", "moment panels", String],
    ["trefftzInteractions", "Trefftz interactions", (v) => v.toLocaleString("en-US")],
];

const COLUMNS: [keyof typeof work, string, string][] = [
    ["halfWing", "this request", "half wing"],
    ["fullSpan", "this request", "full span"],
    ["allOutputs", "all 12 outputs", "full span"],
    ["repeated", "this request", "again, cached"],
];

/** Work counters for four requests, one bar per cell, scaled within each row. */
export function WorkCountersFigure(): ReactNode {
    const label = 168;
    const column = 118;
    const top = 58;
    const row = 30;
    const width = label + COLUMNS.length * column + 8;
    const height = top + ROWS.length * row + 8;
    return (
        <svg
            className={s.svg}
            viewBox={`0 0 ${width} ${height}`}
            role="img"
            aria-label="Work counters for four requests on the example's mesh. The example's half-wing request solves 64 unknowns with 16,384 kernel evaluations and one adjoint; the same request on the full span doubles every count; requesting all twelve outputs adds moment work but drops the adjoint; repeating the request does no new work at all."
        >
            {COLUMNS.map(([key, first, second], c) => (
                <g key={key}>
                    <text className={key === "halfWing" ? s.accentText : s.strong} x={label + c * column} y={20}>
                        {first}
                    </text>
                    <text className={s.small} x={label + c * column} y={38}>
                        {second}
                    </text>
                </g>
            ))}
            {ROWS.map(([counter, name, format], r) => {
                const y = top + r * row;
                const max = Math.max(...COLUMNS.map(([key]) => work[key][counter]));
                return (
                    <g key={counter}>
                        <line className={s.grid} x1={0} x2={width} y1={y - 8} y2={y - 8} />
                        <text className={s.label} x={0} y={y + 12}>
                            {name}
                        </text>
                        {COLUMNS.map(([key], c) => {
                            const value = work[key][counter];
                            const length = max > 0 ? (value / max) * (column - 16) : 0;
                            const x = label + c * column;
                            return (
                                <g key={key}>
                                    <rect
                                        className={key === "halfWing" ? s.accentFill : s.mutedFill}
                                        opacity={key === "halfWing" ? 0.9 : 0.45}
                                        x={x}
                                        y={y}
                                        width={Math.max(value > 0 ? 2 : 0, length)}
                                        height={5}
                                        rx={1}
                                    />
                                    <text className={value === 0 ? s.small : s.mono} x={x} y={y + 19}>
                                        {value === 0 ? "—" : format(value)}
                                    </text>
                                </g>
                            );
                        })}
                    </g>
                );
            })}
        </svg>
    );
}
