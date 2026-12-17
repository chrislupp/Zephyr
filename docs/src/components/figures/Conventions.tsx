import type { ReactNode } from "react";
import { lattice } from "@site/src/data/figures/conventions";
import { Arrow, Drawing, Pair, PathArrow, Sym, planPoints, round, styles as s } from "./primitives";

// Figures for getting-started/conventions. Angles are drawn larger than life so they read.

const ALPHA = (14 * Math.PI) / 180;
const BETA = (16 * Math.PI) / 180;

/** Points on a circle from angle a0 to a1 (screen radians, clockwise positive). */
function arc(cx: number, cy: number, r: number, a0: number, a1: number, n = 32): [number, number][] {
    return Array.from({ length: n + 1 }, (_, i) => {
        const a = a0 + ((a1 - a0) * i) / n;
        return [cx + r * Math.cos(a), cy + r * Math.sin(a)] as [number, number];
    });
}

const path = (points: [number, number][]) => points.map(([x, y], i) => `${i ? "L" : "M"}${round(x)},${round(y)}`).join("");

/** An axis seen end-on: a dot pointing at the reader, a cross pointing away. */
function EndOn({ x, y, toward }: { x: number; y: number; toward: boolean }): ReactNode {
    return (
        <g>
            <circle className={s.ink} cx={x} cy={y} r={7} style={{ strokeWidth: 1.25 }} />
            {toward ? (
                <circle className={s.inkFill} cx={x} cy={y} r={2.2} />
            ) : (
                <path className={s.ink} style={{ strokeWidth: 1.25 }} d={`M${x - 4.5},${y - 4.5}L${x + 4.5},${y + 4.5}M${x + 4.5},${y - 4.5}L${x - 4.5},${y + 4.5}`} />
            )}
        </g>
    );
}

/** Plan view and side view with the body axes and the freestream angles. */
export function ConventionsAxesFigure(): ReactNode {
    // Plan view: nose up the page, x aft down it, y starboard to the right, z toward the reader.
    const cx = 292;
    const wing = [
        [cx, 104],
        [cx + 118, 136],
        [cx + 118, 160],
        [cx, 166],
        [cx - 118, 160],
        [cx - 118, 136],
    ];
    const tail = [
        [cx, 238],
        [cx + 46, 254],
        [cx + 46, 266],
        [cx - 46, 266],
        [cx - 46, 254],
    ];
    const poly = (points: number[][]) => points.map((p) => p.join(",")).join(" ");
    const triad: [number, number] = [52, 58];
    const v0: [number, number] = [52, 188];
    const planLength = 96;
    const v1: [number, number] = [v0[0] + planLength * Math.sin(BETA), v0[1] + planLength * Math.cos(BETA)];

    // Side view: nose left, x aft to the right, z up, y away from the reader.
    const sideY = 196;
    const origin: [number, number] = [52, 128];
    const s0: [number, number] = [60, 300];
    const sideLength = 128;
    const s1: [number, number] = [s0[0] + sideLength * Math.cos(ALPHA), s0[1] - sideLength * Math.sin(ALPHA)];

    return (
        <Pair>
            <svg
                className={s.svg}
                viewBox="0 0 420 330"
                role="img"
                aria-label="Plan view from above, nose at the top: x points aft down the page, y to starboard on the right, z up toward the reader. The freestream arrow points aft and is turned toward starboard by the sideslip angle beta."
            >
                <polygon className={s.raised} points={poly(wing)} />
                <polygon className={s.raised} points={poly(tail)} />
                <rect className={s.raised} x={cx - 11} y={30} width={22} height={248} rx={11} />
                <text className={s.small} x={cx + 18} y={42}>
                    nose
                </text>
                <text className={s.small} x={cx + 118} y={180} textAnchor="end">
                    starboard wing
                </text>

                <Arrow x1={triad[0]} y1={triad[1]} x2={triad[0]} y2={triad[1] + 70} className={s.ink} />
                <Arrow x1={triad[0]} y1={triad[1]} x2={triad[0] + 70} y2={triad[1]} className={s.ink} />
                <EndOn x={triad[0]} y={triad[1]} toward />
                <text className={s.strong} x={triad[0] + 8} y={triad[1] + 80}>
                    x <tspan className={s.small} fontWeight={400}>aft</tspan>
                </text>
                <text className={s.strong} x={triad[0] + 78} y={triad[1] + 5}>
                    y <tspan className={s.small} fontWeight={400}>stbd</tspan>
                </text>
                <text className={s.strong} x={triad[0] - 4} y={triad[1] - 16}>
                    z <tspan className={s.small} fontWeight={400}>up, toward you</tspan>
                </text>

                <line className={`${s.tick} ${s.dashed}`} x1={v0[0]} y1={v0[1]} x2={v0[0]} y2={v0[1] + planLength + 4} />
                <Arrow x1={v0[0]} y1={v0[1]} x2={v1[0]} y2={v1[1]} className={s.connectorAccent} head={9} />
                <path className={s.connector} d={path(arc(v0[0], v0[1], 62, Math.PI / 2, Math.PI / 2 - BETA, 12))} />
                <text className={s.accentText} x={v0[0] + 8} y={v0[1] - 4}>
                    <Sym base="V" sub="∞" />
                </text>
                <text className={s.label} x={v0[0] + 8} y={v0[1] + 80}>
                    β
                </text>
                <text className={s.small} x={210} y={324} textAnchor="middle">
                    plan view, from above
                </text>
            </svg>
            <svg
                className={s.svg}
                viewBox="0 0 420 330"
                role="img"
                aria-label="Side view from the port side, nose at the left: x points aft to the right, z up, y away from the reader. The freestream arrow points aft and is tilted upward by the angle of attack alpha."
            >
                <rect className={s.raised} x={150} y={sideY - 11} width={250} height={22} rx={11} />
                <polygon className={s.raised} points={`362,${sideY - 11} 396,${sideY - 11} 402,${sideY - 68} 382,${sideY - 68}`} />
                <rect className={s.raised} x={228} y={sideY - 3} width={66} height={6} rx={3} />
                <text className={s.small} x={150} y={sideY + 30}>
                    nose
                </text>

                <Arrow x1={origin[0]} y1={origin[1]} x2={origin[0] + 70} y2={origin[1]} className={s.ink} />
                <Arrow x1={origin[0]} y1={origin[1]} x2={origin[0]} y2={origin[1] - 70} className={s.ink} />
                <EndOn x={origin[0]} y={origin[1]} toward={false} />
                <text className={s.strong} x={origin[0] + 78} y={origin[1] + 5}>
                    x <tspan className={s.small} fontWeight={400}>aft</tspan>
                </text>
                <text className={s.strong} x={origin[0] - 4} y={origin[1] - 80}>
                    z <tspan className={s.small} fontWeight={400}>up</tspan>
                </text>
                <text className={s.strong} x={origin[0] - 4} y={origin[1] + 28}>
                    y <tspan className={s.small} fontWeight={400}>starboard, away</tspan>
                </text>

                <line className={`${s.tick} ${s.dashed}`} x1={s0[0]} y1={s0[1]} x2={s0[0] + sideLength + 6} y2={s0[1]} />
                <Arrow x1={s0[0]} y1={s0[1]} x2={s1[0]} y2={s1[1]} className={s.connectorAccent} head={9} />
                <path className={s.connector} d={path(arc(s0[0], s0[1], 92, 0, -ALPHA, 12))} />
                <text className={s.accentText} x={s1[0] + 8} y={s1[1] + 2}>
                    <Sym base="V" sub="∞" />
                </text>
                <text className={s.label} x={s0[0] + 100} y={s0[1] - 6}>
                    α
                </text>
                <text className={s.small} x={210} y={324} textAnchor="middle">
                    side view, from port
                </text>
            </svg>
        </Pair>
    );
}

type MomentPanel = {
    cx: number;
    axis: string;
    toward: boolean;
    coefficient: string;
    moment: string;
    sign: string;
    meaning: string;
    rightHandClockwise: boolean;
    view: "rear" | "side" | "top";
};

function Silhouette({ view, cx, cy }: { view: MomentPanel["view"]; cx: number; cy: number }): ReactNode {
    if (view === "rear") {
        return (
            <g>
                <rect className={s.raised} x={cx - 78} y={cy - 3} width={156} height={6} rx={3} />
                <rect className={s.raised} x={cx - 3} y={cy - 38} width={6} height={36} rx={3} />
                <circle className={s.raised} cx={cx} cy={cy} r={11} />
                <text className={s.small} x={cx + 78} y={cy + 20} textAnchor="end">
                    starboard
                </text>
            </g>
        );
    }
    if (view === "side") {
        return (
            <g>
                <rect className={s.raised} x={cx - 80} y={cy - 8} width={160} height={16} rx={8} />
                <polygon className={s.raised} points={`${cx + 50},${cy - 8} ${cx + 76},${cy - 8} ${cx + 80},${cy - 40} ${cx + 66},${cy - 40}`} />
                <text className={s.small} x={cx - 80} y={cy + 24}>
                    nose
                </text>
            </g>
        );
    }
    return (
        <g>
            <polygon className={s.raised} points={`${cx},${cy - 14} ${cx + 72},${cy + 2} ${cx + 72},${cy + 12} ${cx - 72},${cy + 12} ${cx - 72},${cy + 2}`} />
            <polygon className={s.raised} points={`${cx},${cy + 40} ${cx + 26},${cy + 48} ${cx + 26},${cy + 54} ${cx - 26},${cy + 54} ${cx - 26},${cy + 48}`} />
            <rect className={s.raised} x={cx - 7} y={cy - 56} width={14} height={114} rx={7} />
            <text className={s.small} x={cx + 12} y={cy - 46}>
                nose
            </text>
        </g>
    );
}

/** Positive roll, pitch and yaw coefficients against the right-hand moments. */
export function ConventionsMomentsFigure(): ReactNode {
    const cy = 112;
    const r = 66;
    const panels: MomentPanel[] = [
        { cx: 107, axis: "x", toward: true, coefficient: "l", moment: "x", sign: "−", meaning: "right wing down", rightHandClockwise: false, view: "rear" },
        { cx: 320, axis: "y", toward: false, coefficient: "m", moment: "y", sign: "", meaning: "nose up", rightHandClockwise: true, view: "side" },
        { cx: 533, axis: "z", toward: true, coefficient: "n", moment: "z", sign: "−", meaning: "nose right", rightHandClockwise: false, view: "top" },
    ];
    const views = { rear: "from behind", side: "from port", top: "from above" };
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 262"
            role="img"
            aria-label="Three views. From behind: positive C_l rolls the right wing down, opposite to the right-hand moment about x, so C_l is minus M_x. From the port side: positive C_m pitches the nose up, the same as the right-hand moment about y. From above: positive C_n yaws the nose right, opposite to the right-hand moment about z, so C_n is minus M_z."
        >
            {panels.map((p) => {
                const coefficientArc = arc(p.cx, cy, r, (-150 * Math.PI) / 180, (-30 * Math.PI) / 180);
                // Along the bottom, increasing screen angle is clockwise.
                const [lowerRight, lowerLeft] = [(30 * Math.PI) / 180, (150 * Math.PI) / 180];
                const momentArc = p.rightHandClockwise ? arc(p.cx, cy, r, lowerRight, lowerLeft) : arc(p.cx, cy, r, lowerLeft, lowerRight);
                return (
                    <g key={p.axis}>
                        <Silhouette view={p.view} cx={p.cx} cy={cy} />
                        <EndOn x={p.cx} y={p.view === "top" ? cy + 28 : cy} toward={p.toward} />
                        <text className={s.strong} x={p.cx + 12} y={(p.view === "top" ? cy + 28 : cy) - 10}>
                            {p.axis}
                        </text>
                        <PathArrow points={coefficientArc} className={s.connectorAccent} />
                        <PathArrow points={momentArc} className={`${s.connector} ${s.dashed}`} />
                        <text className={s.accentText} x={p.cx} y={cy - r - 10} textAnchor="middle">
                            <Sym base="C" sub={p.coefficient} /> {">"} 0 · {p.meaning}
                        </text>
                        <text className={s.label} x={p.cx} y={cy + r + 22} textAnchor="middle">
                            <Sym base="M" sub={p.moment} /> {">"} 0, right-hand
                        </text>
                        <text className={s.strong} x={p.cx} y={cy + r + 50} textAnchor="middle">
                            <Sym base="C" sub={p.coefficient} /> = {p.sign}
                            <Sym base="M" sub={p.moment} />
                        </text>
                        <text className={s.small} x={p.cx} y={cy + r + 68} textAnchor="middle">
                            {views[p.view]}
                        </text>
                    </g>
                );
            })}
        </svg>
    );
}

/** Lattice order of a 3 x 3 wing and its mirror: panel indices, strips, surfaces. */
export function ConventionsOrderingFigure(): ReactNode {
    const [wing, mirror] = lattice;
    const strips = (surface: typeof wing) =>
        Array.from({ length: surface.ny }, (_, j) => {
            const q = surface.panels[j * surface.nx];
            return [Math.min(q[1], q[3]), Math.max(q[1], q[3])];
        });
    return (
        <Drawing
            u={[-3, 3]}
            v={[0, 1]}
            margin={[74, 24, 84, 24]}
            ariaLabel="A three by three panel wing and its mirror about y equals zero. Original panels are numbered 0 to 8: down the chord within a strip, then strip by strip outward to starboard. The mirror follows with panels 9 to 17, again chordwise within a strip and strip by strip outward, to port. Strips are numbered 0 to 2 on the original and 3 to 5 on the mirror."
        >
            {(view) => {
                const surfaces = [
                    { surface: wing, first: 0, firstStrip: 0 },
                    { surface: mirror, first: wing.panels.length, firstStrip: wing.ny },
                ];
                const top = view.v(0);
                const bottom = view.v(1);
                return (
                    <g>
                        {surfaces.map(({ surface, first, firstStrip }) => (
                            <g key={surface.name}>
                                {surface.panels.map((quad, index) => {
                                    const cx = view.u((quad[1] + quad[3]) / 2);
                                    const cy = view.v((quad[0] + quad[6]) / 2);
                                    return (
                                        <g key={index}>
                                            <polygon className={surface.mirror ? s.panel : s.highlight} points={planPoints(view, quad)} />
                                            <text className={surface.mirror ? s.mono : s.monoStrong} x={cx} y={cy + 4.5} textAnchor="middle">
                                                {first + index}
                                            </text>
                                        </g>
                                    );
                                })}
                                {strips(surface).map(([y0, y1], j) => (
                                    <text key={j} className={s.small} x={view.u((y0 + y1) / 2)} y={top - 10} textAnchor="middle">
                                        strip {firstStrip + j}
                                    </text>
                                ))}
                            </g>
                        ))}
                        <line className={`${s.ink} ${s.dashed}`} x1={view.u(0)} x2={view.u(0)} y1={top - 30} y2={bottom + 12} />
                        <text className={s.small} x={view.u(0)} y={top - 36} textAnchor="middle">
                            y = 0
                        </text>
                        <Arrow x1={view.u(0.15)} y1={top - 52} x2={view.u(2.9)} y2={top - 52} className={s.connectorAccent} />
                        <Arrow x1={view.u(-0.15)} y1={top - 52} x2={view.u(-2.9)} y2={top - 52} className={s.connector} />
                        <Arrow x1={view.u(3) + 10} y1={top + 4} x2={view.u(3) + 10} y2={bottom - 4} className={s.connectorAccent} />
                        <text className={s.accentText} x={view.u(1.5)} y={bottom + 30} textAnchor="middle">
                            Wing · panels 0–8 · strips 0–2
                        </text>
                        <text className={s.label} x={view.u(-1.5)} y={bottom + 30} textAnchor="middle">
                            Wing (yduplicate) · panels 9–17 · strips 3–5
                        </text>
                        <text className={s.small} x={view.u(0)} y={bottom + 56} textAnchor="middle">
                            chordwise within a strip, strips outward from the root, the mirror after its original
                        </text>
                    </g>
                );
            }}
        </Drawing>
    );
}
