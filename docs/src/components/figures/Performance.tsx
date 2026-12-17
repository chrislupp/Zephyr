import type { ReactNode } from "react";
import { work } from "@site/src/data/figures/performance";
import { Arrow, Sym, styles as s } from "./primitives";

// Figures for guide/performance: what the symmetry accelerations save on one
// mesh, measured by the work counters, and the block structure behind the
// symmetric factorization.

const variants = [
    { key: "full", label: "full", fill: s.mutedFill },
    { key: "mirrorReuse", label: "mirror reuse", fill: s.inkFill },
    { key: "halfWing", label: "half-wing mode", fill: s.accentFill },
] as const;

const group = (n: number) => n.toLocaleString("en-US");

const metrics: { label: string; value: (w: (typeof work)["full"]) => number; format: (v: number) => string }[] = [
    { label: "unknowns", value: (w) => w.unknowns, format: group },
    { label: "operator storage", value: (w) => w.operatorBytes, format: (v) => `${(v / 2 ** 20).toFixed(1)} MiB` },
    { label: "kernel evaluations", value: (w) => w.influenceEvaluations, format: group },
    { label: "Trefftz interactions", value: (w) => w.trefftzInteractions, format: group },
];

/** Work counters for one request under the three settings, each bar relative to the full solve. */
export function SymmetryWorkFigure(): ReactNode {
    const x0 = 176;
    const span = 340;
    const bar = 12;
    const step = 17;
    const groupHeight = variants.length * step + 18;
    const top = 44;
    return (
        <svg
            className={s.svg}
            viewBox={`0 0 640 ${top + metrics.length * groupHeight}`}
            role="img"
            aria-label={`Work counters for lift and far-field induced drag on an 8 by 32 half-wing mesh mirrored about y = 0. Unknowns: ${work.full.unknowns} full, ${work.mirrorReuse.unknowns} with mirror reuse, ${work.halfWing.unknowns} in half-wing mode. Operator storage drops to a quarter in half-wing mode. Kernel evaluations: ${group(work.full.influenceEvaluations)} full and ${group(work.mirrorReuse.influenceEvaluations)} with either acceleration. Trefftz interactions halve in half-wing mode only.`}
        >
            {variants.map((v, i) => (
                <g key={v.key}>
                    <rect className={v.fill} x={x0 + i * 150} y={8} width={12} height={12} rx={2} />
                    <text className={s.label} x={x0 + i * 150 + 20} y={19}>
                        {v.label}
                    </text>
                </g>
            ))}
            {metrics.map((m, j) => {
                const y = top + j * groupHeight;
                const full = m.value(work.full);
                return (
                    <g key={m.label}>
                        <text className={s.strong} x={x0 - 14} y={y + step + bar / 2 + 4} textAnchor="end">
                            {m.label}
                        </text>
                        <line className={s.tick} x1={x0} x2={x0} y1={y - 3} y2={y + variants.length * step} />
                        {variants.map((v, i) => {
                            const value = m.value(work[v.key]);
                            const length = (span * value) / full;
                            return (
                                <g key={v.key}>
                                    <rect className={v.fill} x={x0} y={y + i * step} width={length} height={bar} rx={2} />
                                    <text className={s.small} x={x0 + length + 8} y={y + i * step + bar - 1.5}>
                                        {m.format(value)}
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

function Block({ x, y, size, label, tone = "plain" }: { x: number; y: number; size: number; label: ReactNode; tone?: "plain" | "accent" | "empty" }): ReactNode {
    const className = tone === "accent" ? s.boxAccent : tone === "empty" ? s.ghost : s.box;
    return (
        <g>
            <rect className={className} x={x} y={y} width={size} height={size} />
            {tone !== "empty" && (
                <text className={tone === "accent" ? s.accentText : s.strong} x={x + size / 2} y={y + size / 2 + 5} textAnchor="middle">
                    {label}
                </text>
            )}
        </g>
    );
}

/** The mirror-symmetric system, its two half-size blocks, and the one block half-wing mode keeps. */
export function SymmetricBlocksFigure(): ReactNode {
    const n = 152;
    const half = n / 2;
    const top = 24;
    const panels = [36, 258, 500];
    const P = <Sym base="P" />;
    const Q = <Sym base="Q" />;
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 262"
            role="img"
            aria-label="Left: the full system matrix of a mirrored lattice has the block form P, Q in the first row and Q, P in the second, factored as one N by N LU. Middle: in the symmetric and antisymmetric basis it separates into two half-size blocks, P plus Q and P minus Q, with zero coupling, costing a quarter of the full factorization. Right: half-wing mode keeps only P plus Q, the same half-size system, with no second set of unknowns."
        >
            <Block x={panels[0]} y={top} size={half} label={P} />
            <Block x={panels[0] + half} y={top} size={half} label={Q} />
            <Block x={panels[0]} y={top + half} size={half} label={Q} />
            <Block x={panels[0] + half} y={top + half} size={half} label={P} />

            <Block x={panels[1]} y={top} size={half} label={<>{P} + {Q}</>} tone="accent" />
            <Block x={panels[1] + half} y={top} size={half} label="" tone="empty" />
            <Block x={panels[1]} y={top + half} size={half} label="" tone="empty" />
            <Block x={panels[1] + half} y={top + half} size={half} label={<>{P} − {Q}</>} tone="accent" />

            <Block x={panels[2]} y={top + half / 2} size={half} label={<>{P} + {Q}</>} tone="accent" />

            <text className={s.small} x={panels[1] + half * 1.5} y={top + half / 2 + 4} textAnchor="middle">
                0
            </text>
            <text className={s.small} x={panels[1] + half / 2} y={top + half * 1.5 + 4} textAnchor="middle">
                0
            </text>
            <Arrow x1={panels[0] + n + 16} y1={top + half} x2={panels[1] - 16} y2={top + half} />
            <Arrow x1={panels[1] + n + 16} y1={top + half} x2={panels[2] - 16} y2={top + half} className={s.faint} />

            {[
                [panels[0] + half, "full LU", "N³"],
                [panels[1] + half, "symmetric factorization", "2 × (N/2)³ = N³/4"],
                [panels[2] + half / 2, "half-wing mode", "(N/2)³ = N³/8"],
            ].map(([x, title, detail]) => (
                <g key={title as string}>
                    <text className={s.strong} x={x as number} y={top + n + 30} textAnchor="middle">
                        {title}
                    </text>
                    <text className={s.small} x={x as number} y={top + n + 50} textAnchor="middle">
                        {detail}
                    </text>
                </g>
            ))}
        </svg>
    );
}
