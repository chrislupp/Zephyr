import type { ReactNode } from "react";
import { Arrow, Drawing, Marker, Pair, PathArrow, Sym, round, styles as s } from "./primitives";

// Schematics for guide/vlm-theory. Uniform panels, so the quarter and
// three-quarter chord stations are geometric.

const PANEL_CHORD = 0.6;

/** One panel's horseshoe vortex in plan view and in a chordwise section. */
export function HorseshoeFigure(): ReactNode {
    const bound = PANEL_CHORD + 0.25 * PANEL_CHORD;
    const control = PANEL_CHORD + 0.75 * PANEL_CHORD;
    const chord = 3 * PANEL_CHORD;
    const legEnd = 2.75;

    // Chordwise section, x aft to the right, z up.
    const sx = (x: number) => 40 + (x / chord) * 330;
    const baseY = 170;
    const camber = 0.42;
    const camberZ = (x: number) => camber * 4 * (x / chord) * (1 - x / chord);
    const camberSlope = (x: number) => (camber * 4 * (1 - (2 * x) / chord)) / chord;
    const k = 330 / chord;
    const slope = camberSlope(control);
    const nLength = 78;
    const norm = Math.hypot(slope, 1);
    const [nx, nz] = [-slope / norm, 1 / norm];
    const camberPath = Array.from({ length: 41 }, (_, i) => {
        const x = (chord * i) / 40;
        return `${i ? "L" : "M"}${round(sx(x))},${round(baseY - k * camberZ(x))}`;
    }).join("");
    const cpY = baseY - k * camberZ(control);
    const alpha = (9 * Math.PI) / 180;

    return (
        <Pair>
            <Drawing
                u={[0, 3]}
                v={[0, legEnd]}
                width={420}
                margin={[40, 150, 18, 12]}
                ariaLabel="Plan view of a patch of three by three panels with one panel highlighted. Its bound vortex runs across the panel at the quarter chord, two trailing legs run from its ends straight aft past the trailing edge to infinity, the control point sits at mid-span on the three-quarter chord, and the force point at the centre of the bound vortex."
            >
                {(view) => {
                    const labelX = view.u(3) + 18;
                    return (
                        <g>
                            {[0, 1, 2].flatMap((j) =>
                                [0, 1, 2].map((i) => (
                                    <rect
                                        key={`${i}${j}`}
                                        className={i === 1 && j === 1 ? s.highlight : s.panel}
                                        x={view.u(j)}
                                        y={view.v(i * PANEL_CHORD)}
                                        width={view.scale}
                                        height={PANEL_CHORD * view.scale}
                                    />
                                )),
                            )}
                            <line className={s.accent} style={{ strokeWidth: 3 }} x1={view.u(1)} x2={view.u(2)} y1={view.v(bound)} y2={view.v(bound)} />
                            {[1, 2].map((u) => (
                                <g key={u}>
                                    <line className={s.connectorAccent} x1={view.u(u)} x2={view.u(u)} y1={view.v(bound)} y2={view.v(chord)} />
                                    <Arrow x1={view.u(u)} x2={view.u(u)} y1={view.v(chord)} y2={view.v(legEnd)} className={`${s.connectorAccent} ${s.dashed}`} />
                                </g>
                            ))}
                            <Marker kind="ring" tone="accent" x={view.u(1.5)} y={view.v(bound)} />
                            <circle className={s.accentFill} cx={view.u(1.5)} cy={view.v(control)} r={3.75} />

                            <line className={s.tick} x1={view.u(1)} x2={view.u(2)} y1={view.v(0) - 14} y2={view.v(0) - 14} />
                            {[1, 2].map((u) => (
                                <line key={u} className={s.tick} x1={view.u(u)} x2={view.u(u)} y1={view.v(0) - 19} y2={view.v(0) - 9} />
                            ))}
                            <text className={s.label} x={view.u(1.5)} y={view.v(0) - 22} textAnchor="middle">
                                strip
                            </text>

                            <line className={s.connector} x1={view.u(1.5) + 6} y1={view.v(bound) - 4} x2={labelX - 6} y2={view.v(0.42)} />
                            <text className={s.label} x={labelX} y={view.v(0.42) + 4.5}>
                                force point
                            </text>
                            <line className={s.connector} x1={view.u(2) + 4} y1={view.v(bound)} x2={labelX - 6} y2={view.v(bound)} />
                            <text className={s.label} x={labelX} y={view.v(bound) + 4.5}>
                                bound vortex, ¼
                            </text>
                            <line className={s.connector} x1={view.u(1.5) + 6} y1={view.v(control)} x2={labelX - 6} y2={view.v(control)} />
                            <text className={s.label} x={labelX} y={view.v(control) + 4.5}>
                                control point, ¾
                            </text>
                            <line className={s.connector} x1={view.u(2) + 4} y1={view.v(2.3)} x2={labelX - 6} y2={view.v(2.3)} />
                            <text className={s.label} x={labelX} y={view.v(2.3) + 4.5}>
                                trailing legs, to ∞
                            </text>
                            <text className={s.small} x={labelX} y={view.v(chord) + 4}>
                                trailing edge
                            </text>
                        </g>
                    );
                }}
            </Drawing>
            <svg
                className={s.svg}
                viewBox="0 0 420 270"
                role="img"
                aria-label="Chordwise section through the same strip. The panels lie flat on the chord line; the camber line is drawn above it for reference. The bound vortex, seen end-on, sits at the quarter chord of the highlighted panel; at its three-quarter chord the control point carries the normal, tilted by the local camber slope, where the flow must be tangent."
            >
                <path className={s.ghost} d={camberPath} />
                <line className={s.ink} x1={sx(0)} x2={sx(chord)} y1={baseY} y2={baseY} />
                <line className={s.accent} style={{ strokeWidth: 3 }} x1={sx(PANEL_CHORD)} x2={sx(2 * PANEL_CHORD)} y1={baseY} y2={baseY} />
                {[0, 1, 2, 3].map((i) => (
                    <line key={i} className={s.tick} x1={sx(i * PANEL_CHORD)} x2={sx(i * PANEL_CHORD)} y1={baseY - 6} y2={baseY + 6} />
                ))}
                <circle className={`${s.accent} ${s.surfaceFill}`} cx={sx(bound)} cy={baseY} r={7} />
                <circle className={s.accentFill} cx={sx(bound)} cy={baseY} r={2.2} />
                <text className={s.accentText} x={sx(bound) - 4} y={baseY - 14} textAnchor="end">
                    Γ
                </text>
                <circle className={s.accentFill} cx={sx(control)} cy={baseY} r={3.75} />
                <line className={`${s.tick} ${s.dotted}`} x1={sx(control)} x2={sx(control)} y1={baseY} y2={cpY} />
                <Arrow x1={sx(control)} y1={baseY} x2={sx(control) + nLength * nx} y2={baseY - nLength * nz} className={s.connectorAccent} />
                <text className={s.accentText} x={sx(control) + nLength * nx + 8} y={baseY - nLength * nz + 4}>
                    normal
                </text>
                <text className={s.label} x={sx(control) + nLength * nx + 68} y={baseY - nLength * nz + 4}>
                    V · <tspan fontStyle="italic">n</tspan> = 0
                </text>
                <text className={s.small} x={sx(chord * 0.2)} y={baseY - k * camberZ(chord * 0.2) - 12} textAnchor="middle">
                    camber line
                </text>

                <line className={`${s.tick} ${s.dashed}`} x1={14} x2={118} y1={250} y2={250} />
                <Arrow x1={14} y1={250} x2={14 + 110 * Math.cos(alpha)} y2={250 - 110 * Math.sin(alpha)} className={s.ink} />
                <text className={s.label} x={130} y={236}>
                    <Sym base="V" sub="∞" />, α
                </text>

                <text className={s.small} x={sx(bound)} y={baseY + 24} textAnchor="middle">
                    ¼
                </text>
                <text className={s.small} x={sx(control)} y={baseY + 24} textAnchor="middle">
                    ¾
                </text>
                <text className={s.small} x={sx(1.5 * PANEL_CHORD)} y={baseY + 44} textAnchor="middle">
                    panel chord
                </text>
                <text className={s.small} x={sx(0)} y={baseY + 24} textAnchor="middle">
                    LE
                </text>
                <text className={s.small} x={sx(chord)} y={baseY + 24} textAnchor="middle">
                    TE
                </text>
            </svg>
        </Pair>
    );
}

type Mechanism = {
    name: string;
    detail: string;
    portPanels: boolean;
    portUnknowns: boolean;
    fold?: boolean;
};

/** The three symmetry mechanisms: real mirror, image plane, folded half-wing. */
export function SymmetryFigure(): ReactNode {
    const mechanisms: Mechanism[] = [
        { name: "y_duplicate", detail: "real mirror · 2N unknowns", portPanels: true, portUnknowns: true },
        { name: "SymmetryConfig", detail: "image plane · N unknowns", portPanels: false, portUnknowns: false },
        { name: "SolverMode::HalfWing", detail: "folded · N unknowns", portPanels: true, portUnknowns: false, fold: true },
    ];
    const half = 84;
    const depth = 34;
    const top = 58;
    const strips = 4;
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 196"
            role="img"
            aria-label="Three ways to model a symmetric wing. y_duplicate: both halves are real panels, each with its own unknowns, 2N in all. SymmetryConfig: only the starboard half has panels and unknowns; the port half is an image that contributes influence only. SolverMode HalfWing: both halves have panels, but only the starboard circulations are unknowns, and the reflected influence is folded into one N by N system."
        >
            {mechanisms.map((m, index) => {
                const cx = 107 + index * 213;
                const xs = Array.from({ length: strips }, (_, j) => (j + 0.5) * (half / strips));
                return (
                    <g key={m.name}>
                        <line className={`${s.tick} ${s.dashed}`} x1={cx} x2={cx} y1={top - 18} y2={top + depth + 12} />
                        <rect className={s.highlight} x={cx} y={top} width={half} height={depth} />
                        <rect className={m.portPanels ? s.panel : s.ghost} x={cx - half} y={top} width={half} height={depth} />
                        {xs.map((x) => (
                            <g key={x}>
                                <circle className={s.accentFill} cx={cx + x} cy={top + depth / 2} r={3.5} />
                                {m.portUnknowns ? (
                                    <circle className={s.accentFill} cx={cx - x} cy={top + depth / 2} r={3.5} />
                                ) : m.portPanels ? (
                                    <Marker kind="ring" tone="muted" x={cx - x} y={top + depth / 2} />
                                ) : null}
                            </g>
                        ))}
                        {!m.portPanels && (
                            <text className={s.small} x={cx - half / 2} y={top + depth / 2 + 4} textAnchor="middle">
                                image
                            </text>
                        )}
                        {m.fold && (
                            <PathArrow
                                className={s.connectorAccent}
                                points={Array.from({ length: 25 }, (_, i) => {
                                    const a = Math.PI + (Math.PI * i) / 24;
                                    return [cx + 42 * Math.cos(a), top - 30 + 20 * Math.sin(a)] as [number, number];
                                })}
                            />
                        )}
                        <text className={s.small} x={cx} y={top - 24} textAnchor="middle">
                            y = 0
                        </text>
                        <text className={s.monoStrong} x={cx} y={top + depth + 38} textAnchor="middle">
                            {m.name}
                        </text>
                        <text className={s.small} x={cx} y={top + depth + 58} textAnchor="middle">
                            {m.detail}
                        </text>
                        {m.fold && (
                            <text className={s.small} x={cx} y={top + depth + 78} textAnchor="middle">
                                <Sym base="A" sub="same" /> + <Sym base="A" sub="reflected" />
                            </text>
                        )}
                    </g>
                );
            })}
        </svg>
    );
}

/** Where the near field and the far field each read the solution. */
export function NearFarFigure(): ReactNode {
    const nx = 4;
    const ny = 8;
    const trefftz = 2.5;
    return (
        <Drawing
            u={[-4, 4]}
            v={[0, trefftz + 0.15]}
            margin={[26, 150, 20, 12]}
            ariaLabel="Plan view of a four by eight panel wing. Near-field forces are evaluated at the centre of every bound vortex, one per panel. The trailing legs of each strip run aft to the Trefftz plane far downstream, where the far field integrates each strip's total circulation."
        >
            {(view) => {
                const width = 8 / ny;
                const chord = 1 / nx;
                const labelX = view.u(4) + 18;
                return (
                    <g>
                        {Array.from({ length: ny + 1 }, (_, j) => -4 + j * width).map((y) => (
                            <g key={y}>
                                <line className={s.faint} x1={view.u(y)} x2={view.u(y)} y1={view.v(1)} y2={view.v(trefftz)} />
                                <circle className={s.inkFill} cx={view.u(y)} cy={view.v(trefftz)} r={2.6} />
                            </g>
                        ))}
                        {Array.from({ length: ny }, (_, j) =>
                            Array.from({ length: nx }, (_, i) => {
                                const y0 = -4 + j * width;
                                const x0 = i * chord;
                                return (
                                    <g key={`${i}-${j}`}>
                                        <rect className={s.panel} x={view.u(y0)} y={view.v(x0)} width={width * view.scale} height={chord * view.scale} />
                                        <line className={s.accent} x1={view.u(y0)} x2={view.u(y0 + width)} y1={view.v(x0 + chord / 4)} y2={view.v(x0 + chord / 4)} />
                                        <circle className={s.accentFill} cx={view.u(y0 + width / 2)} cy={view.v(x0 + chord / 4)} r={2.6} />
                                    </g>
                                );
                            }),
                        )}
                        <rect className={s.outline} x={view.u(-4)} y={view.v(0)} width={8 * view.scale} height={view.scale} />
                        <line className={`${s.ink} ${s.dashed}`} x1={view.u(-4) - 6} x2={view.u(4) + 6} y1={view.v(trefftz)} y2={view.v(trefftz)} />

                        <text className={s.accentText} x={labelX} y={view.v(0.3)}>
                            near field
                        </text>
                        <text className={s.small} x={labelX} y={view.v(0.3) + 18}>
                            every bound vortex
                        </text>
                        <text className={s.strong} x={labelX} y={view.v(trefftz) - 14}>
                            far field
                        </text>
                        <text className={s.small} x={labelX} y={view.v(trefftz) + 4}>
                            Trefftz plane
                        </text>
                        <text className={s.small} x={labelX} y={view.v(trefftz) + 20}>
                            strip Γ, wake only
                        </text>
                        <text className={s.small} x={labelX} y={view.v(1.75)}>
                            trailing legs
                        </text>
                    </g>
                );
            }}
        </Drawing>
    );
}
