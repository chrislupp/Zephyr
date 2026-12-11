import type { ReactNode } from "react";
import { spacing } from "@site/src/data/figures/geometry";
import { lattice } from "@site/src/data/figures/geometry-planform";
import { Drawing, outline, planPoints, styles as s } from "./primitives";

// Figures for guide/geometry.

const wing = lattice.find((surface) => !surface.mirror)!;

/** The page's two-section wing: the sections and the planform the mesher builds between them. */
export function SectionsPlanformFigure(): ReactNode {
    const root = { x: 0, y: 0, chord: 2 };
    const tip = { x: 1.8, y: 7, chord: 0.8 };
    return (
        <Drawing
            u={[0, 7]}
            v={[0, 2.6]}
            margin={[50, 150, 16, 20]}
            ariaLabel="Plan view of the starboard half of the Geometry page wing. The root section at y = 0 has its leading edge at the origin and a 2 m chord; the tip section at y = 7 has its leading edge at x = 1.8 and a 0.8 m chord. Between them the 8 by 24 panel lattice follows straight leading and trailing edges, with uniform strips spanwise and cosine panels chordwise."
        >
            {(view) => {
                const labelX = view.u(7) + 18;
                return (
                    <g>
                        {wing.panels.map((quad, index) => (
                            <polygon key={index} className={s.panel} points={planPoints(view, quad)} />
                        ))}
                        <polygon className={s.outline} points={outline(view, wing)} />
                        {[root, tip].map((section) => (
                            <g key={section.y}>
                                <line
                                    className={s.accent}
                                    style={{ strokeWidth: 3 }}
                                    x1={view.u(section.y)}
                                    x2={view.u(section.y)}
                                    y1={view.v(section.x)}
                                    y2={view.v(section.x + section.chord)}
                                />
                                <circle className={s.accentFill} cx={view.u(section.y)} cy={view.v(section.x)} r={4.5} />
                            </g>
                        ))}
                        <text className={s.accentText} x={view.u(0)} y={view.v(0) - 30}>
                            root section
                        </text>
                        <text className={s.mono} x={view.u(0)} y={view.v(0) - 12}>
                            LE (0, 0, 0) · c 2 · twist 2°
                        </text>
                        <text className={s.accentText} x={labelX} y={view.v(tip.x) - 18}>
                            tip section
                        </text>
                        <text className={s.mono} x={labelX} y={view.v(tip.x) + 2}>
                            LE (1.8, 7, 0.3)
                        </text>
                        <text className={s.mono} x={labelX} y={view.v(tip.x) + 20}>
                            c 0.8 · twist −2°
                        </text>
                        <text className={s.small} x={view.u(3.6)} y={view.v(0.82) - 8} textAnchor="middle" transform={`rotate(${(Math.atan2(view.v(1.8) - view.v(0), view.u(7) - view.u(0)) * 180) / Math.PI} ${view.u(3.6)} ${view.v(0.82) - 8})`}>
                            leading edge, linear between sections
                        </text>
                    </g>
                );
            }}
        </Drawing>
    );
}

/** Edge positions of the four spacing laws over one interval. */
export function SpacingLawsFigure(): ReactNode {
    const x0 = 118;
    const x1 = 612;
    const rowTop = 26;
    const gap = 40;
    const sx = (t: number) => x0 + t * (x1 - x0);
    const bottom = rowTop + (spacing.length - 1) * gap;
    return (
        <svg
            className={s.svg}
            viewBox={`0 0 640 ${bottom + 54}`}
            role="img"
            aria-label="Panel edges of the four spacing laws for 11 panels over one interval from 0 to 1. Uniform: equal intervals. Cosine: edges crowd toward both ends. Sine: edges crowd toward the end at 1. Blend: between uniform and cosine, mildly crowded at both ends."
        >
            {spacing.map((law, row) => {
                const y = rowTop + row * gap;
                return (
                    <g key={law.name}>
                        <text className={s.monoStrong} x={x0 - 18} y={y + 4.5} textAnchor="end">
                            {law.name}
                        </text>
                        {law.edges.slice(0, -1).map((edge, i) => (
                            <rect key={i} className={i % 2 === 0 ? s.accentSoft : s.boxQuiet} x={sx(edge)} y={y - 9} width={sx(law.edges[i + 1]) - sx(edge)} height={18} />
                        ))}
                        {law.edges.map((edge, i) => (
                            <line key={`e${i}`} className={s.ink} style={{ strokeWidth: 1.25 }} x1={sx(edge)} x2={sx(edge)} y1={y - 11} y2={y + 11} />
                        ))}
                    </g>
                );
            })}
            {[0, 0.25, 0.5, 0.75, 1].map((t) => (
                <g key={t}>
                    <line className={s.tick} x1={sx(t)} x2={sx(t)} y1={bottom + 14} y2={bottom + 19} />
                    <text className={s.small} x={sx(t)} y={bottom + 33} textAnchor="middle">
                        {t}
                    </text>
                </g>
            ))}
            <line className={s.tick} x1={x0} x2={x1} y1={bottom + 14} y2={bottom + 14} />
            <text className={s.small} x={x0} y={bottom + 50}>
                start of interval
            </text>
            <text className={s.small} x={x1} y={bottom + 50} textAnchor="end">
                end of interval
            </text>
        </svg>
    );
}

/** Node numbering of a direct mesh and where one panel's vortex and control point sit. */
export function MeshIndexingFigure(): ReactNode {
    const nx = 3;
    const ny = 4;
    // A swept, tapered grid: direct meshes take any node positions.
    const nodeAt = (i: number, j: number): [number, number] => {
        const y = j * 1.1;
        const le = 0.22 * y;
        const chord = 2.0 - 0.18 * y;
        return [le + (chord * i) / nx, y];
    };
    const panel = { i: 1, j: 3 };
    const lerp = (a: [number, number], b: [number, number], t: number): [number, number] => [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
    return (
        <Drawing
            u={[0, ny * 1.1]}
            v={[0, 2.0]}
            margin={[46, 170, 24, 54]}
            ariaLabel="A direct mesh with 3 chordwise by 4 spanwise panels: 4 rows by 5 columns of nodes, numbered row by row as i times 5 plus j. Row i runs chordwise from the leading edge, column j spanwise. In the highlighted panel between rows 1 and 2, the bound vortex lies a quarter of the way from row 1 to row 2 and the control point three quarters of the way."
        >
            {(view) => {
                const p = (pt: [number, number]) => view.at(pt[1], pt[0]);
                const quad = [nodeAt(panel.i, panel.j), nodeAt(panel.i, panel.j + 1), nodeAt(panel.i + 1, panel.j + 1), nodeAt(panel.i + 1, panel.j)];
                const boundL = lerp(quad[0], quad[3], 0.25);
                const boundR = lerp(quad[1], quad[2], 0.25);
                const controlL = lerp(quad[0], quad[3], 0.75);
                const controlR = lerp(quad[1], quad[2], 0.75);
                const control = lerp(controlL, controlR, 0.5);
                const labelX = view.u(ny * 1.1) + 40;
                return (
                    <g>
                        <polygon className={s.highlight} points={quad.map((q) => p(q).join(",")).join(" ")} />
                        {Array.from({ length: nx + 1 }, (_, i) => (
                            <polyline key={`r${i}`} className={s.panel} points={Array.from({ length: ny + 1 }, (_, j) => p(nodeAt(i, j)).join(",")).join(" ")} />
                        ))}
                        {Array.from({ length: ny + 1 }, (_, j) => (
                            <polyline key={`c${j}`} className={s.panel} points={Array.from({ length: nx + 1 }, (_, i) => p(nodeAt(i, j)).join(",")).join(" ")} />
                        ))}
                        <line className={s.accent} style={{ strokeWidth: 3 }} x1={p(boundL)[0]} y1={p(boundL)[1]} x2={p(boundR)[0]} y2={p(boundR)[1]} />
                        <circle className={s.accentFill} cx={p(control)[0]} cy={p(control)[1]} r={3.75} />
                        {Array.from({ length: nx + 1 }, (_, i) =>
                            Array.from({ length: ny + 1 }, (_, j) => {
                                const [x, y] = p(nodeAt(i, j));
                                return (
                                    <g key={`n${i}${j}`}>
                                        <circle className={s.inkFill} cx={x} cy={y} r={2.6} />
                                        <text className={s.mono} x={x + 5} y={y - 6}>
                                            {i * (ny + 1) + j}
                                        </text>
                                    </g>
                                );
                            }),
                        )}
                        {Array.from({ length: nx + 1 }, (_, i) => (
                            <text key={`il${i}`} className={s.small} x={p(nodeAt(i, 0))[0] - 12} y={p(nodeAt(i, 0))[1] + 4} textAnchor="end">
                                i = {i}
                            </text>
                        ))}
                        {Array.from({ length: ny + 1 }, (_, j) => (
                            <text key={`jl${j}`} className={s.small} x={p(nodeAt(0, j))[0]} y={p(nodeAt(0, j))[1] - 24} textAnchor="middle">
                                j = {j}
                            </text>
                        ))}
                        <line className={s.connector} x1={p(boundR)[0] + 4} y1={p(boundR)[1]} x2={labelX - 6} y2={p(boundR)[1] - 16} />
                        <text className={s.label} x={labelX} y={p(boundR)[1] - 11.5}>
                            bound vortex, ¼
                        </text>
                        <line className={s.connector} x1={p(control)[0] + 6} y1={p(control)[1]} x2={labelX - 6} y2={p(control)[1] + 16} />
                        <text className={s.label} x={labelX} y={p(control)[1] + 20.5}>
                            control point, ¾
                        </text>
                        <text className={s.mono} x={labelX} y={p(nodeAt(nx, ny))[1] + 4}>
                            i * (ny + 1) + j
                        </text>
                    </g>
                );
            }}
        </Drawing>
    );
}
