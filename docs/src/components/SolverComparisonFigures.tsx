import type { ReactNode } from "react";
import { config, results, type Row } from "@site/src/data/solver-comparison";
import styles from "./SolverComparisonFigures.module.css";

// Figures for the Verification & Validation pages, drawn from the committed
// benchmark results (benchmarks/solver-comparison/results, exported to
// src/data/solver-comparison.ts), so they show the measured data rather than
// a drawing of it.

const round = (value: number): number => Math.round(value * 100) / 100;

// ── Series ───────────────────────────────────────────────────────────────────
// Seven series cannot be told apart by hue alone in a palette without green,
// so every series also has its own marker and dash pattern, and the legend
// repeats both.

type Marker = "circle" | "ring" | "square" | "triangle" | "diamond" | "cross" | "plus";

type Series = {
    key: string;
    code: string;
    variant: "function" | "function_converged" | "gradient";
    label: string;
    marker: Marker;
    className: string;
};

const CODE_STYLE: Record<string, { label: string; marker: Marker; className: string }> = {
    avl: { label: "AVL", marker: "circle", className: styles.sAvl },
    optvl: { label: "OptVL", marker: "ring", className: styles.sOptvl },
    oas: { label: "OpenAeroStruct", marker: "square", className: styles.sOas },
    vortexlattice: { label: "VortexLattice.jl", marker: "triangle", className: styles.sVlj },
    vspaero: { label: "VSPAERO", marker: "diamond", className: styles.sVsp },
    dust: { label: "DUST", marker: "cross", className: styles.sDust },
    zephyr: { label: "Zephyr", marker: "plus", className: styles.sZephyr },
};

const series = (
    code: string,
    variant: Series["variant"] = "function",
    label?: string,
    className?: string,
): Series => ({
    key: `${code}-${variant}`,
    code,
    variant,
    label: label ?? CODE_STYLE[code].label,
    marker: CODE_STYLE[code].marker,
    className: className ?? CODE_STYLE[code].className,
});

const rows = (s: Series): Row[] => results[s.code]?.[s.variant] ?? [];

// ── Plot frame ───────────────────────────────────────────────────────────────

const FRAME = { left: 96, top: 18, width: 560, height: 300 };
const VIEW_WIDTH = FRAME.left + FRAME.width + 24;

type Axis = {
    min: number;
    max: number;
    log: boolean;
    ticks: number[];
    format: (v: number) => string;
    label: string;
};

const project = (axis: Axis, value: number, length: number): number => {
    const t = axis.log
        ? (Math.log10(value) - Math.log10(axis.min)) / (Math.log10(axis.max) - Math.log10(axis.min))
        : (value - axis.min) / (axis.max - axis.min);
    return t * length;
};

const xAt = (axis: Axis, v: number): number => FRAME.left + project(axis, v, FRAME.width);
const yAt = (axis: Axis, v: number): number => FRAME.top + FRAME.height - project(axis, v, FRAME.height);

const PANEL_TICKS = [64, 128, 256, 512, 1024, 2048, 4096, 8192];
const PANEL_AXIS: Axis = {
    min: 48,
    max: 11000,
    log: true,
    ticks: PANEL_TICKS,
    format: (v) => (v >= 1000 ? `${v / 1024}k` : `${v}`),
    label: "Panels (full span)",
};

function MarkerShape({ marker, x, y }: { marker: Marker; x: number; y: number }): ReactNode {
    const r = 4;
    switch (marker) {
        case "circle":
            return <circle className={styles.markFill} cx={x} cy={y} r={r} />;
        case "ring":
            return <circle className={styles.markOpen} cx={x} cy={y} r={r} />;
        case "square":
            return <rect className={styles.markFill} x={x - r} y={y - r} width={2 * r} height={2 * r} />;
        case "triangle":
            return (
                <polygon
                    className={styles.markOpen}
                    points={`${x},${y - r - 1} ${x + r + 0.5},${y + r} ${x - r - 0.5},${y + r}`}
                />
            );
        case "diamond":
            return (
                <polygon
                    className={styles.markFill}
                    points={`${x},${y - r - 1} ${x + r + 1},${y} ${x},${y + r + 1} ${x - r - 1},${y}`}
                />
            );
        case "cross":
            return (
                <path
                    className={styles.markStroke}
                    d={`M${x - r},${y - r}L${x + r},${y + r}M${x - r},${y + r}L${x + r},${y - r}`}
                />
            );
        case "plus":
            return (
                <path
                    className={styles.markStroke}
                    d={`M${x - r - 1},${y}L${x + r + 1},${y}M${x},${y - r - 1}L${x},${y + r + 1}`}
                />
            );
    }
}

type Reference = { label: string; exponent: number; through: [number, number] };

type ChartProps = {
    title: string;
    data: Series[];
    value: (row: Row) => number | undefined;
    y: Axis;
    references?: Reference[];
};

const LEGEND_ROW = 22;
const LEGEND_COLUMNS = 3;

function Chart({ title, data, value, y, references = [] }: ChartProps): ReactNode {
    const bottom = FRAME.top + FRAME.height;
    const legendTop = bottom + 62;
    const legendRows = Math.ceil(data.length / LEGEND_COLUMNS);
    const height = legendTop + legendRows * LEGEND_ROW + 8;
    const columnWidth = FRAME.width / LEGEND_COLUMNS;
    const clipId = `clip-${title.replace(/\W+/g, "-")}`;

    return (
        <svg
            className={styles.figure}
            viewBox={`0 0 ${VIEW_WIDTH} ${height}`}
            role="img"
            aria-label={title}
        >
            <defs>
                <clipPath id={clipId}>
                    <rect x={FRAME.left} y={FRAME.top} width={FRAME.width} height={FRAME.height} />
                </clipPath>
            </defs>

            {/* grid */}
            {y.ticks.map((t) => (
                <line
                    key={`gy${t}`}
                    className={styles.grid}
                    x1={FRAME.left}
                    x2={FRAME.left + FRAME.width}
                    y1={yAt(y, t)}
                    y2={yAt(y, t)}
                />
            ))}
            {PANEL_AXIS.ticks.map((t) => (
                <line
                    key={`gx${t}`}
                    className={styles.grid}
                    x1={xAt(PANEL_AXIS, t)}
                    x2={xAt(PANEL_AXIS, t)}
                    y1={FRAME.top}
                    y2={bottom}
                />
            ))}

            {/* reference slopes */}
            <g clipPath={`url(#${clipId})`}>
                {references.map((ref) => {
                    const [n0, t0] = ref.through;
                    const at = (n: number): number => t0 * (n / n0) ** ref.exponent;
                    const n1 = PANEL_AXIS.min;
                    const n2 = PANEL_AXIS.max;
                    return (
                        <line
                            key={ref.label}
                            className={styles.reference}
                            x1={xAt(PANEL_AXIS, n1)}
                            y1={yAt(y, at(n1))}
                            x2={xAt(PANEL_AXIS, n2)}
                            y2={yAt(y, at(n2))}
                        />
                    );
                })}
            </g>
            {references.map((ref) => {
                const [n0, t0] = ref.through;
                const n = 6000;
                return (
                    <text
                        key={`l${ref.label}`}
                        className={styles.referenceLabel}
                        x={xAt(PANEL_AXIS, n) + 4}
                        y={yAt(y, t0 * (n / n0) ** ref.exponent) - 6}
                    >
                        {ref.label}
                    </text>
                );
            })}

            {/* data */}
            <g clipPath={`url(#${clipId})`}>
                {data.map((s) => {
                    const points = rows(s)
                        .map((r) => [r.panels, value(r)] as const)
                        .filter((p): p is readonly [number, number] => p[1] !== undefined);
                    return (
                        <g key={s.key} className={s.className}>
                            <polyline
                                className={styles.line}
                                points={points
                                    .map(([n, v]) => `${round(xAt(PANEL_AXIS, n))},${round(yAt(y, v))}`)
                                    .join(" ")}
                            />
                            {points.map(([n, v]) => (
                                <MarkerShape
                                    key={n}
                                    marker={s.marker}
                                    x={round(xAt(PANEL_AXIS, n))}
                                    y={round(yAt(y, v))}
                                />
                            ))}
                        </g>
                    );
                })}
            </g>

            {/* axes */}
            <line className={styles.axis} x1={FRAME.left} y1={bottom} x2={FRAME.left + FRAME.width} y2={bottom} />
            <line className={styles.axis} x1={FRAME.left} y1={FRAME.top} x2={FRAME.left} y2={bottom} />
            {PANEL_AXIS.ticks.map((t) => (
                <text key={`tx${t}`} className={styles.label} x={xAt(PANEL_AXIS, t)} y={bottom + 20} textAnchor="middle">
                    {PANEL_AXIS.format(t)}
                </text>
            ))}
            <text className={styles.label} x={FRAME.left + FRAME.width / 2} y={bottom + 44} textAnchor="middle">
                {PANEL_AXIS.label}
            </text>
            {y.ticks.map((t) => (
                <text key={`ty${t}`} className={styles.label} x={FRAME.left - 10} y={yAt(y, t) + 4.5} textAnchor="end">
                    {y.format(t)}
                </text>
            ))}
            <text
                className={styles.label}
                transform={`translate(16 ${FRAME.top + FRAME.height / 2}) rotate(-90)`}
                textAnchor="middle"
            >
                {y.label}
            </text>

            {/* legend */}
            {data.map((s, i) => {
                const x = FRAME.left + (i % LEGEND_COLUMNS) * columnWidth;
                const yy = legendTop + Math.floor(i / LEGEND_COLUMNS) * LEGEND_ROW;
                return (
                    <g key={`k${s.key}`} className={s.className}>
                        <line className={styles.line} x1={x} y1={yy} x2={x + 30} y2={yy} />
                        <MarkerShape marker={s.marker} x={x + 15} y={yy} />
                        <text className={styles.legend} x={x + 40} y={yy + 4.5}>
                            {s.label}
                        </text>
                    </g>
                );
            })}
        </svg>
    );
}

const decades = (from: number, to: number): number[] => {
    const out: number[] = [];
    for (let e = from; e <= to; e += 1) out.push(10 ** e);
    return out;
};

const formatSeconds = (v: number): string => {
    if (v >= 1) return `${v} s`;
    if (v >= 1e-3) return `${v * 1e3} ms`;
    return `${round(v * 1e6)} µs`;
};

const TIME_AXIS = (min: number, max: number, from: number, to: number): Axis => ({
    min,
    max,
    log: true,
    ticks: decades(from, to),
    format: formatSeconds,
    label: "Wall-clock time",
});

// ── Exported figures ─────────────────────────────────────────────────────────

const FUNCTION_SERIES: Series[] = [
    series("avl"),
    series("optvl"),
    series("oas"),
    series("vortexlattice"),
    series("vspaero", "function", "VSPAERO, default", styles.sVspDefault),
    series("vspaero", "function_converged", "VSPAERO, converged"),
    series("dust"),
    series("zephyr"),
];

export function FunctionTimeFigure(): ReactNode {
    return (
        <Chart
            title="Wall-clock time of one function evaluation against full-span panel count, log-log, for each code."
            data={FUNCTION_SERIES}
            value={(r) => r.seconds}
            y={TIME_AXIS(1.2e-4, 300, -3, 2)}
            references={[
                { label: "N²", exponent: 2, through: [1024, 0.02] },
                { label: "N³", exponent: 3, through: [1024, 0.2] },
            ]}
        />
    );
}

const GRADIENT_SERIES: Series[] = [
    series("optvl", "gradient"),
    series("oas", "gradient"),
    series("vortexlattice", "gradient"),
    series("vspaero", "gradient"),
    series("zephyr", "gradient"),
];

export function GradientTimeFigure(): ReactNode {
    return (
        <Chart
            title="Wall-clock time of one function evaluation with gradients against full-span panel count, log-log, for each code that provides gradients."
            data={GRADIENT_SERIES}
            value={(r) => r.seconds}
            y={TIME_AXIS(3e-4, 3000, -3, 3)}
        />
    );
}

// ── Benchmark wing ───────────────────────────────────────────────────────────
// Plan view of the full span with the 256-panel lattice (8 chordwise, 16
// spanwise per semispan). Spanwise across, chordwise down, one scale for both.

const W = config.wing;
const LATTICE = { nc: 8, ns: 16 };
const PLAN = { left: 90, top: 34, width: 560 };
const PLAN_SCALE = PLAN.width / (2 * W.semispan);
const tanSweep = Math.tan((W.le_sweep_deg * Math.PI) / 180);

const leX = (y: number): number => Math.abs(y) * tanSweep;
const chordAt = (y: number): number =>
    W.root_chord + (W.tip_chord - W.root_chord) * (Math.abs(y) / W.semispan);
const px = (y: number): number => PLAN.left + (y + W.semispan) * PLAN_SCALE;
const py = (x: number): number => PLAN.top + x * PLAN_SCALE;

export function BenchmarkWingFigure(): ReactNode {
    const nsFull = 2 * LATTICE.ns;
    const spanStations = Array.from({ length: nsFull + 1 }, (_, j) => -W.semispan + (2 * W.semispan * j) / nsFull);
    const chordStations = Array.from({ length: LATTICE.nc + 1 }, (_, i) => i / LATTICE.nc);
    const tipTe = leX(W.semispan) + W.tip_chord;
    const bottom = py(Math.max(tipTe, W.root_chord)) + 56;
    const height = bottom + 56;
    const outline = [
        [-W.semispan, leX(W.semispan)],
        [0, 0],
        [W.semispan, leX(W.semispan)],
        [W.semispan, tipTe],
        [0, W.root_chord],
        [-W.semispan, tipTe],
        [-W.semispan, leX(W.semispan)],
    ]
        .map(([y, x]) => `${round(px(y))},${round(py(x))}`)
        .join(" ");

    return (
        <svg
            className={styles.figure}
            viewBox={`0 0 ${PLAN.left + PLAN.width + 90} ${height}`}
            role="img"
            aria-label="Plan view of the benchmark wing: span 10 m, root chord 1.5 m, tip chord 0.6 m, leading-edge sweep 25 degrees, shown with the 256-panel lattice of 8 chordwise and 16 spanwise panels per semispan."
        >
            {chordStations.map((f) => (
                <polyline
                    key={`c${f}`}
                    className={styles.lattice}
                    points={spanStations
                        .map((y) => `${round(px(y))},${round(py(leX(y) + f * chordAt(y)))}`)
                        .join(" ")}
                />
            ))}
            {spanStations.map((y) => (
                <line
                    key={`s${y}`}
                    className={styles.lattice}
                    x1={round(px(y))}
                    y1={round(py(leX(y)))}
                    x2={round(px(y))}
                    y2={round(py(leX(y) + chordAt(y)))}
                />
            ))}
            <polyline className={styles.outline} points={outline} />

            {/* freestream direction */}
            <line className={styles.axis} x1={px(-W.semispan) + 6} y1={PLAN.top - 4} x2={px(-W.semispan) + 6} y2={PLAN.top + 46} />
            <path
                className={styles.arrowHead}
                d={`M${px(-W.semispan) + 2},${PLAN.top + 38} L${px(-W.semispan) + 6},${PLAN.top + 48} L${px(-W.semispan) + 10},${PLAN.top + 38} Z`}
            />
            <text className={styles.label} x={px(-W.semispan) + 16} y={PLAN.top + 30}>
                V∞
            </text>

            {/* dimensions */}
            <line className={styles.tick} x1={px(-W.semispan)} y1={bottom} x2={px(W.semispan)} y2={bottom} />
            <line className={styles.tick} x1={px(-W.semispan)} y1={bottom - 5} x2={px(-W.semispan)} y2={bottom + 5} />
            <line className={styles.tick} x1={px(W.semispan)} y1={bottom - 5} x2={px(W.semispan)} y2={bottom + 5} />
            <text className={styles.label} x={px(0)} y={bottom + 22} textAnchor="middle">
                span {2 * W.semispan} m
            </text>
            <line className={styles.tick} x1={px(0)} y1={py(W.root_chord) + 4} x2={px(0)} y2={py(W.root_chord) + 22} />
            <text className={styles.label} x={px(0)} y={py(W.root_chord) + 38} textAnchor="middle">
                root chord {W.root_chord} m
            </text>
            <text className={styles.label} x={px(W.semispan) + 8} y={py(leX(W.semispan) + W.tip_chord / 2) - 6}>
                tip chord
            </text>
            <text className={styles.label} x={px(W.semispan) + 8} y={py(leX(W.semispan) + W.tip_chord / 2) + 12}>
                {W.tip_chord} m
            </text>
            <text className={styles.label} x={px(W.semispan * 0.5)} y={py(leX(W.semispan * 0.5)) - 12}>
                {W.le_sweep_deg}° leading-edge sweep
            </text>
        </svg>
    );
}

// ── Tables ───────────────────────────────────────────────────────────────────

const LABELS: Record<string, string> = Object.fromEntries(
    Object.entries(CODE_STYLE).map(([k, v]) => [k, v.label]),
);

const formatTime = (seconds: number | undefined): string => {
    if (seconds === undefined) return "—";
    if (seconds >= 10) return `${seconds.toFixed(1)} s`;
    if (seconds >= 1) return `${seconds.toFixed(2)} s`;
    if (seconds >= 0.01) return `${(seconds * 1e3).toFixed(0)} ms`;
    return `${(seconds * 1e3).toFixed(2)} ms`;
};

type TableEntry = { code: string; variant: Series["variant"]; label?: string };

const at = (entry: TableEntry, panels: number): Row | undefined =>
    results[entry.code]?.[entry.variant]?.find((r) => r.panels === panels);

/** Median wall-clock times at the given lattice sizes. */
export function TimingTable({
    entries,
    panels,
}: {
    entries: TableEntry[];
    panels: number[];
}): ReactNode {
    return (
        <table>
            <thead>
                <tr>
                    <th>Code</th>
                    {panels.map((n) => (
                        <th key={n} style={{ textAlign: "right" }}>
                            {n} panels
                        </th>
                    ))}
                </tr>
            </thead>
            <tbody>
                {entries.map((e) => (
                    <tr key={`${e.code}-${e.variant}`}>
                        <td>{e.label ?? LABELS[e.code]}</td>
                        {panels.map((n) => (
                            <td key={n} style={{ textAlign: "right", fontVariantNumeric: "tabular-nums" }}>
                                {formatTime(at(e, n)?.seconds)}
                            </td>
                        ))}
                    </tr>
                ))}
            </tbody>
        </table>
    );
}

/** Ratio of gradient time to function time at the given lattice sizes. */
export function GradientRatioTable({
    entries,
    panels,
}: {
    entries: (TableEntry & { functionVariant?: Series["variant"] })[];
    panels: number[];
}): ReactNode {
    return (
        <table>
            <thead>
                <tr>
                    <th>Code</th>
                    {panels.map((n) => (
                        <th key={n} style={{ textAlign: "right" }}>
                            {n} panels
                        </th>
                    ))}
                </tr>
            </thead>
            <tbody>
                {entries.map((e) => (
                    <tr key={e.code}>
                        <td>{e.label ?? LABELS[e.code]}</td>
                        {panels.map((n) => {
                            const g = at(e, n)?.seconds;
                            const f = at({ code: e.code, variant: e.functionVariant ?? "function" }, n)?.seconds;
                            return (
                                <td key={n} style={{ textAlign: "right", fontVariantNumeric: "tabular-nums" }}>
                                    {g !== undefined && f !== undefined ? (g / f).toFixed(1) : "—"}
                                </td>
                            );
                        })}
                    </tr>
                ))}
            </tbody>
        </table>
    );
}
