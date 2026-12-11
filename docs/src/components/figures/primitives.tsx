import type { ReactNode } from "react";
import s from "./figure.module.css";

// Building blocks shared by every documentation figure: a chart frame, a
// drawing at one scale in both directions, the lattice and mesh helpers that
// draw solver geometry, and the boxes and arrows of the flow diagrams. Each
// figure stays an inline SVG, so it scales with the page, follows the theme
// and keeps its text selectable.

export { s as styles };

export const round = (value: number): number => Math.round(value * 100) / 100;

export const minus = (text: string): string => text.replace(/^-/, "−");

export const fixed =
    (digits: number) =>
    (value: number): string =>
        minus(value.toFixed(digits));

/** A symbol with a subscript, for use inside an SVG `<text>`. */
export function Sym({ base, sub, italic = true }: { base: string; sub?: string; italic?: boolean }): ReactNode {
    return (
        <>
            <tspan fontStyle={italic ? "italic" : undefined}>{base}</tspan>
            {sub && (
                <>
                    <tspan dy="0.32em" fontSize="0.72em">
                        {sub}
                    </tspan>
                    <tspan dy="-0.32em">{"​"}</tspan>
                </>
            )}
        </>
    );
}

export function Pair({ children }: { children: ReactNode }): ReactNode {
    return <div className={s.pair}>{children}</div>;
}

// ── Arrows ───────────────────────────────────────────────────────────────────

type ArrowProps = {
    x1: number;
    y1: number;
    x2: number;
    y2: number;
    className?: string;
    head?: number;
    both?: boolean;
};

function head(x1: number, y1: number, x2: number, y2: number, size: number): string {
    const angle = Math.atan2(y2 - y1, x2 - x1);
    const spread = 0.42;
    const a = [x2 - size * Math.cos(angle - spread), y2 - size * Math.sin(angle - spread)];
    const b = [x2 - size * Math.cos(angle + spread), y2 - size * Math.sin(angle + spread)];
    return `M${round(x2)},${round(y2)}L${round(a[0])},${round(a[1])}L${round(b[0])},${round(b[1])}Z`;
}

/** A straight arrow. The head is a filled path, so no marker ids are needed. */
export function Arrow({ x1, y1, x2, y2, className = s.connector, head: size = 8, both = false }: ArrowProps): ReactNode {
    const fill = className === s.connectorAccent || className === s.accent ? s.accentFill : className === s.ink || className === s.axis ? s.inkFill : s.mutedFill;
    return (
        <g>
            <line className={className} x1={x1} y1={y1} x2={x2} y2={y2} />
            <path className={fill} d={head(x1, y1, x2, y2, size)} />
            {both && <path className={fill} d={head(x2, y2, x1, y1, size)} />}
        </g>
    );
}

/** An arrow along a path of points, with the head on the last segment. */
export function PathArrow({ points, className = s.connector, size = 8 }: { points: [number, number][]; className?: string; size?: number }): ReactNode {
    const fill = className === s.connectorAccent ? s.accentFill : s.mutedFill;
    const [a, b] = [points[points.length - 2], points[points.length - 1]];
    return (
        <g>
            <polyline className={className} points={points.map(([x, y]) => `${round(x)},${round(y)}`).join(" ")} />
            <path className={fill} d={head(a[0], a[1], b[0], b[1], size)} />
        </g>
    );
}

// ── Charts ───────────────────────────────────────────────────────────────────

export type Axis = {
    min: number;
    max: number;
    ticks: number[];
    label: ReactNode;
    format?: (value: number) => string;
    log?: boolean;
};

export type Tone = "ink" | "accent" | "muted" | "faint";

export type Series = {
    points: [number, number][];
    tone: Tone;
    label?: ReactNode;
    line?: boolean;
    markers?: "dot" | "ring" | "square" | false;
    dash?: "dashed" | "dotted";
};

export type Projection = {
    x: (value: number) => number;
    y: (value: number) => number;
    left: number;
    top: number;
    width: number;
    height: number;
};

const toneLine: Record<Tone, string> = { ink: s.ink, accent: s.accent, muted: s.muted, faint: s.faint };
const toneFill: Record<Tone, string> = { ink: s.inkFill, accent: s.accentFill, muted: s.mutedFill, faint: s.mutedFill };

function scale(axis: Axis, length: number): (value: number) => number {
    if (axis.log) {
        const [a, b] = [Math.log10(axis.min), Math.log10(axis.max)];
        return (value) => ((Math.log10(value) - a) / (b - a)) * length;
    }
    return (value) => ((value - axis.min) / (axis.max - axis.min)) * length;
}

export function Marker({ kind, tone, x, y }: { kind: "dot" | "ring" | "square"; tone: Tone; x: number; y: number }): ReactNode {
    if (kind === "ring") {
        return <circle className={`${toneLine[tone]} ${s.surfaceFill}`} cx={x} cy={y} r={4} />;
    }
    if (kind === "square") {
        return <rect className={toneFill[tone]} x={x - 3.5} y={y - 3.5} width={7} height={7} />;
    }
    return <circle className={toneFill[tone]} cx={x} cy={y} r={3.25} />;
}

type ChartProps = {
    x: Axis;
    y: Axis;
    series: Series[];
    ariaLabel: string;
    width?: number;
    height?: number;
    left?: number;
    /** Draw a rule at y = 0 when the range spans it. */
    zero?: boolean;
    legend?: boolean;
    legendColumns?: number;
    under?: (p: Projection) => ReactNode;
    overlay?: (p: Projection) => ReactNode;
};

export function Chart({
    x,
    y,
    series,
    ariaLabel,
    width = 640,
    height = 300,
    left = 72,
    zero = false,
    legend = true,
    legendColumns = 3,
    under,
    overlay,
}: ChartProps): ReactNode {
    const top = 14;
    const plotWidth = width - left - 20;
    const sx = scale(x, plotWidth);
    const sy = scale(y, height);
    const p: Projection = {
        x: (v) => left + sx(v),
        y: (v) => top + height - sy(v),
        left,
        top,
        width: plotWidth,
        height,
    };
    const bottom = top + height;
    const labelled = series.filter((entry) => entry.label);
    const legendTop = bottom + 66;
    const legendRows = legend ? Math.ceil(labelled.length / legendColumns) : 0;
    const total = legendTop + (legendRows > 0 ? legendRows * 22 : -30);
    const column = plotWidth / legendColumns;
    const clip = (v: number, axis: Axis) => v >= Math.min(axis.min, axis.max) - 1e-12 && v <= Math.max(axis.min, axis.max) + 1e-12;
    const xFormat = x.format ?? ((v: number) => minus(String(v)));
    const yFormat = y.format ?? ((v: number) => minus(String(v)));

    return (
        <svg className={s.svg} viewBox={`0 0 ${width} ${total}`} role="img" aria-label={ariaLabel}>
            {y.ticks.map((t) => (
                <line key={`gy${t}`} className={s.grid} x1={left} x2={left + plotWidth} y1={p.y(t)} y2={p.y(t)} />
            ))}
            {zero && y.min < 0 && y.max > 0 && (
                <line className={s.tick} x1={left} x2={left + plotWidth} y1={p.y(0)} y2={p.y(0)} />
            )}
            {zero && x.min < 0 && x.max > 0 && (
                <line className={s.tick} x1={p.x(0)} x2={p.x(0)} y1={top} y2={bottom} />
            )}
            {under?.(p)}
            {series.map((entry, index) => {
                const points = entry.points.filter(([a, b]) => clip(a, x) && clip(b, y));
                return (
                    <g key={index}>
                        {entry.line !== false && (
                            <polyline
                                className={`${toneLine[entry.tone]} ${entry.dash ? s[entry.dash] : ""}`}
                                points={points.map(([a, b]) => `${round(p.x(a))},${round(p.y(b))}`).join(" ")}
                            />
                        )}
                        {entry.markers &&
                            points.map(([a, b], i) => (
                                <Marker key={i} kind={entry.markers as "dot"} tone={entry.tone} x={p.x(a)} y={p.y(b)} />
                            ))}
                    </g>
                );
            })}
            <line className={s.axis} x1={left} y1={top} x2={left} y2={bottom} />
            <line className={s.axis} x1={left} y1={bottom} x2={left + plotWidth} y2={bottom} />
            {y.ticks.map((t) => (
                <g key={`ty${t}`}>
                    <line className={s.tick} x1={left - 5} x2={left} y1={p.y(t)} y2={p.y(t)} />
                    <text className={s.label} x={left - 9} y={p.y(t) + 4.5} textAnchor="end">
                        {yFormat(t)}
                    </text>
                </g>
            ))}
            {x.ticks.map((t) => (
                <g key={`tx${t}`}>
                    <line className={s.tick} x1={p.x(t)} x2={p.x(t)} y1={bottom} y2={bottom + 5} />
                    <text className={s.label} x={p.x(t)} y={bottom + 20} textAnchor="middle">
                        {xFormat(t)}
                    </text>
                </g>
            ))}
            <text className={s.label} x={left + plotWidth / 2} y={bottom + 44} textAnchor="middle">
                {x.label}
            </text>
            <text
                className={s.label}
                x={16}
                y={top + height / 2}
                textAnchor="middle"
                transform={`rotate(-90 16 ${top + height / 2})`}
            >
                {y.label}
            </text>
            {overlay?.(p)}
            {legend &&
                labelled.map((entry, index) => {
                    const lx = left + (index % legendColumns) * column;
                    const ly = legendTop + Math.floor(index / legendColumns) * 22;
                    return (
                        <g key={`l${index}`}>
                            {entry.line !== false && (
                                <line
                                    className={`${toneLine[entry.tone]} ${entry.dash ? s[entry.dash] : ""}`}
                                    x1={lx}
                                    x2={lx + 28}
                                    y1={ly}
                                    y2={ly}
                                />
                            )}
                            {entry.markers && <Marker kind={entry.markers} tone={entry.tone} x={lx + 14} y={ly} />}
                            <text className={s.label} x={lx + 36} y={ly + 4.5}>
                                {entry.label}
                            </text>
                        </g>
                    );
                })}
        </svg>
    );
}

// ── Drawings at one scale ────────────────────────────────────────────────────

/** Maps model coordinates (u across, v down the page) to the drawing. */
export type View = {
    at: (u: number, v: number) => [number, number];
    u: (u: number) => number;
    v: (v: number) => number;
    scale: number;
};

type DrawingProps = {
    /** Model extent: [uMin, uMax] across and [vMin, vMax] down. */
    u: [number, number];
    v: [number, number];
    ariaLabel: string;
    width?: number;
    /** Room around the model, in drawing units: top, right, bottom, left. */
    margin?: [number, number, number, number];
    /** Cap on the drawing height, which shrinks the scale for tall models. */
    maxHeight?: number;
    children: (view: View) => ReactNode;
};

export function Drawing({ u, v, ariaLabel, width = 640, margin = [24, 24, 24, 24], maxHeight, children }: DrawingProps): ReactNode {
    const [top, right, bottom, left] = margin;
    let k = (width - left - right) / (u[1] - u[0]);
    if (maxHeight && (v[1] - v[0]) * k > maxHeight) {
        k = maxHeight / (v[1] - v[0]);
    }
    const offset = left + (width - left - right - (u[1] - u[0]) * k) / 2;
    const view: View = {
        u: (value) => offset + (value - u[0]) * k,
        v: (value) => top + (value - v[0]) * k,
        at: (a, b) => [offset + (a - u[0]) * k, top + (b - v[0]) * k],
        scale: k,
    };
    const height = top + (v[1] - v[0]) * k + bottom;
    return (
        <svg className={s.svg} viewBox={`0 0 ${width} ${round(height)}`} role="img" aria-label={ariaLabel}>
            {children(view)}
        </svg>
    );
}

// ── Solver geometry ──────────────────────────────────────────────────────────

/** Plan-view panel corners `x, y` x4, optionally followed by a value. */
export type Quad = number[];

export type LatticeSurface = { name: string; mirror: boolean; nx: number; ny: number; panels: Quad[] };

export type MeshSurface = { name: string; nx: number; ny: number; nodes: number[][] };

/** Plan view, span across and chordwise aft down the page. */
export const planPoints = (view: View, quad: Quad): string =>
    [0, 2, 4, 6].map((i) => view.at(quad[i + 1], quad[i]).map(round).join(",")).join(" ");

export const node = (mesh: MeshSurface, i: number, j: number): number[] => mesh.nodes[i * (mesh.ny + 1) + j];

/** Plan-view quads of a direct mesh, `mirror` reflecting it about y = 0. */
export function meshQuads(mesh: MeshSurface, mirror = false): Quad[] {
    const quads: Quad[] = [];
    const flip = mirror ? -1 : 1;
    for (let j = 0; j < mesh.ny; j += 1) {
        for (let i = 0; i < mesh.nx; i += 1) {
            const [a, b, c, d] = [node(mesh, i, j), node(mesh, i, j + 1), node(mesh, i + 1, j + 1), node(mesh, i + 1, j)];
            quads.push([a[0], flip * a[1], b[0], flip * b[1], c[0], flip * c[1], d[0], flip * d[1]]);
        }
    }
    return quads;
}

/** Bounds of plan-view quads: [xMin, xMax, yMin, yMax]. */
export function bounds(quads: Quad[]): [number, number, number, number] {
    let [x0, x1, y0, y1] = [Infinity, -Infinity, Infinity, -Infinity];
    for (const q of quads) {
        for (const i of [0, 2, 4, 6]) {
            x0 = Math.min(x0, q[i]);
            x1 = Math.max(x1, q[i]);
            y0 = Math.min(y0, q[i + 1]);
            y1 = Math.max(y1, q[i + 1]);
        }
    }
    return [x0, x1, y0, y1];
}

/** The outline of one surface from its panels: leading edge out, trailing edge back. */
export function outline(view: View, surface: { nx: number; ny: number; panels: Quad[] }): string {
    const { nx, ny, panels } = surface;
    const front: [number, number][] = [];
    const back: [number, number][] = [];
    for (let j = 0; j < ny; j += 1) {
        const first = panels[j * nx];
        const last = panels[j * nx + nx - 1];
        if (j === 0) {
            front.push([first[1], first[0]]);
            back.push([last[7], last[6]]);
        }
        front.push([first[3], first[2]]);
        back.push([last[5], last[4]]);
    }
    return [...front, ...back.reverse(), front[0]].map(([a, b]) => view.at(a, b).map(round).join(",")).join(" ");
}

// ── Colour ───────────────────────────────────────────────────────────────────

/** The site's "ice" data map, dark navy to pale blue. */
export const ICE = ["#0c1a3a", "#16357a", "#1f55c4", "#3f8cff", "#86c0ff", "#d6ebff"];

export function ice(t: number): string {
    const clamped = Math.min(1, Math.max(0, t));
    const position = clamped * (ICE.length - 1);
    const i = Math.min(ICE.length - 2, Math.floor(position));
    const f = position - i;
    const parse = (hex: string) => [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16));
    const [a, b] = [parse(ICE[i]), parse(ICE[i + 1])];
    return `rgb(${a.map((c, k) => Math.round(c + f * (b[k] - c))).join(",")})`;
}

/** A horizontal colour bar with its end labels and a caption. */
export function ColorBar({ x, y, width, low, high, label }: { x: number; y: number; width: number; low: string; high: string; label: ReactNode }): ReactNode {
    const steps = 48;
    return (
        <g>
            {Array.from({ length: steps }, (_, i) => (
                <rect key={i} x={x + (i * width) / steps} y={y} width={width / steps + 0.5} height={10} fill={ice(i / (steps - 1))} />
            ))}
            <text className={s.small} x={x} y={y + 26}>
                {low}
            </text>
            <text className={s.small} x={x + width} y={y + 26} textAnchor="end">
                {high}
            </text>
            <text className={s.label} x={x + width / 2} y={y + 26} textAnchor="middle">
                {label}
            </text>
        </g>
    );
}

// ── Diagram boxes ────────────────────────────────────────────────────────────

type BoxProps = {
    x: number;
    y: number;
    width: number;
    height?: number;
    title: ReactNode;
    detail?: ReactNode;
    tone?: "plain" | "accent" | "quiet";
    mono?: boolean;
};

export function Box({ x, y, width, height = 52, title, detail, tone = "plain", mono = false }: BoxProps): ReactNode {
    const className = tone === "accent" ? s.boxAccent : tone === "quiet" ? s.boxQuiet : s.box;
    const cx = x + width / 2;
    return (
        <g>
            <rect className={className} x={x} y={y} width={width} height={height} rx={6} />
            <text className={tone === "accent" ? s.accentText : s.strong} x={cx} y={detail ? y + height / 2 - 4 : y + height / 2 + 5} textAnchor="middle">
                {title}
            </text>
            {detail && (
                <text className={mono ? s.mono : s.small} x={cx} y={y + height / 2 + 14} textAnchor="middle">
                    {detail}
                </text>
            )}
        </g>
    );
}
