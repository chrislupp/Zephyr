import type { ReactNode } from "react";
import { lattice, vortices } from "@site/src/data/figures/quickstart";
import { Arrow, Box, ColorBar, Drawing, PathArrow, Sym, ice, outline, planPoints, styles as s } from "./primitives";

// Figures for getting-started/quickstart, from the page's own 4 x 16 wing at 5 degrees.

const wing = lattice[0];
const gammaMax = Math.max(...wing.panels.map((q) => q[8]));

// The zoom shows strips 8 to 10: the root strip of the starboard half and the two outboard of it.
const zoomStrips = [8, 9, 10];
const highlight = { strip: 10, panel: 1 };
const panelIndex = (strip: number, panel: number) => strip * wing.nx + panel;

/** The whole lattice coloured by circulation, then three strips enlarged with their vortices. */
export function QuickstartLatticeFigure(): ReactNode {
    const zoomLeft = wing.panels[panelIndex(zoomStrips[0], 0)][1];
    const zoomRight = wing.panels[panelIndex(zoomStrips[2], 0)][3];
    return (
        <>
            <Drawing
                u={[-5, 5]}
                v={[0, 1]}
                margin={[44, 24, 62, 24]}
                ariaLabel="Plan view of the 10 m by 1 m rectangular wing, 4 chordwise by 16 spanwise panels, coloured by solved circulation: largest at the leading edge near the root, falling toward the tips and the trailing edge."
            >
                {(view) => (
                    <g>
                        {wing.panels.map((quad, index) => (
                            <polygon key={index} className={s.panelFilled} fill={ice(quad[8] / gammaMax)} points={planPoints(view, quad)} />
                        ))}
                        <polygon className={s.outline} points={outline(view, wing)} />
                        <rect
                            className={s.connectorAccent}
                            x={view.u(zoomLeft) - 3}
                            y={view.v(0) - 3}
                            width={view.u(zoomRight) - view.u(zoomLeft) + 6}
                            height={view.v(1) - view.v(0) + 6}
                            rx={2}
                        />
                        <text className={s.accentText} x={view.u(zoomRight) + 8} y={view.v(0) - 8}>
                            enlarged below
                        </text>
                        <Arrow x1={view.u(-4.6)} y1={6} x2={view.u(-4.6)} y2={view.v(0) - 6} className={s.ink} />
                        <text className={s.label} x={view.u(-4.6) + 10} y={24}>
                            <Sym base="V" sub="∞" />, α = 5°
                        </text>
                        <ColorBar
                            x={view.u(-2.4)}
                            y={view.v(1) + 18}
                            width={view.u(2.4) - view.u(-2.4)}
                            low="0"
                            high={gammaMax.toFixed(3)}
                            label="panel circulation Γ"
                        />
                    </g>
                )}
            </Drawing>
            <Drawing
                u={[zoomLeft, zoomRight]}
                v={[0, 1.42]}
                width={640}
                margin={[40, 170, 12, 40]}
                ariaLabel="Three strips of the lattice enlarged. Each panel carries a bound vortex segment across its span near the front of the panel and a control point behind it. One panel's horseshoe vortex is highlighted: its bound leg and two trailing legs running aft past the trailing edge."
            >
                {(view) => {
                    const hi = panelIndex(highlight.strip, highlight.panel);
                    const [bx1, by1, bx2, by2, cx, cy] = vortices[hi];
                    const labelX = view.u(zoomRight) + 22;
                    const strip = zoomStrips[0];
                    const [sy0, sy1] = [wing.panels[panelIndex(strip, 0)][1], wing.panels[panelIndex(strip, 0)][3]];
                    const legEnd = 1.36;
                    return (
                        <g>
                            {zoomStrips.flatMap((j) =>
                                Array.from({ length: wing.nx }, (_, i) => {
                                    const index = panelIndex(j, i);
                                    return (
                                        <polygon
                                            key={index}
                                            className={index === hi ? s.highlight : s.panel}
                                            points={planPoints(view, wing.panels[index])}
                                        />
                                    );
                                }),
                            )}
                            {zoomStrips.flatMap((j) =>
                                Array.from({ length: wing.nx }, (_, i) => {
                                    const index = panelIndex(j, i);
                                    if (index === hi) {
                                        return null;
                                    }
                                    const [x1, y1, x2, y2, px, py] = vortices[index];
                                    const [a, b] = [view.at(y1, x1), view.at(y2, x2)];
                                    const [c0, c1] = view.at(py, px);
                                    return (
                                        <g key={`v${index}`}>
                                            <line className={s.accent} x1={a[0]} y1={a[1]} x2={b[0]} y2={b[1]} />
                                            <circle className={s.inkFill} cx={c0} cy={c1} r={2.6} />
                                        </g>
                                    );
                                }),
                            )}
                            {[
                                [by1, bx1],
                                [by2, bx2],
                            ].map(([y, x]) => (
                                <g key={y}>
                                    <line className={s.connectorAccent} x1={view.u(y)} y1={view.v(x)} x2={view.u(y)} y2={view.v(1)} />
                                    <Arrow x1={view.u(y)} y1={view.v(1)} x2={view.u(y)} y2={view.v(legEnd)} className={`${s.connectorAccent} ${s.dashed}`} />
                                </g>
                            ))}
                            <line className={s.accent} style={{ strokeWidth: 3 }} x1={view.u(by1)} y1={view.v(bx1)} x2={view.u(by2)} y2={view.v(bx2)} />
                            <circle className={s.inkFill} cx={view.u(cy)} cy={view.v(cx)} r={3.75} />
                            <polygon className={s.outline} points={outline(view, { nx: wing.nx, ny: zoomStrips.length, panels: zoomStrips.flatMap((j) => wing.panels.slice(j * wing.nx, (j + 1) * wing.nx)) })} />

                            <line className={s.connector} x1={view.u(by2) + 4} y1={view.v(bx1)} x2={labelX - 6} y2={view.v(bx1)} />
                            <text className={s.label} x={labelX} y={view.v(bx1) + 4.5}>
                                bound vortex
                            </text>
                            <line className={s.connector} x1={view.u(cy) + 6} y1={view.v(cx)} x2={labelX - 6} y2={view.v(cx)} />
                            <text className={s.label} x={labelX} y={view.v(cx) + 4.5}>
                                control point
                            </text>
                            <line className={s.connector} x1={view.u(by2) + 4} y1={view.v(1.22)} x2={labelX - 6} y2={view.v(1.22)} />
                            <text className={s.label} x={labelX} y={view.v(1.22) + 4.5}>
                                trailing legs
                            </text>
                            <text className={s.small} x={labelX} y={view.v(1) - 6}>
                                trailing edge
                            </text>

                            <line className={s.tick} x1={view.u(sy0)} x2={view.u(sy1)} y1={view.v(0) - 14} y2={view.v(0) - 14} />
                            {[sy0, sy1].map((y) => (
                                <line key={y} className={s.tick} x1={view.u(y)} x2={view.u(y)} y1={view.v(0) - 19} y2={view.v(0) - 9} />
                            ))}
                            <text className={s.label} x={view.u((sy0 + sy1) / 2)} y={view.v(0) - 22} textAnchor="middle">
                                one strip, 4 panels
                            </text>
                            <text className={s.small} x={view.u(sy0)} y={view.v(1.4)} textAnchor="middle">
                                y = 0
                            </text>
                        </g>
                    );
                }}
            </Drawing>
        </>
    );
}

/** The four parts of an analysis and what the solver keeps between conditions. */
export function QuickstartFlowFigure(): ReactNode {
    const w = 140;
    const xs = [2, 167, 333, 498];
    const top = 22;
    const h = 56;
    const mid = top + h / 2;
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 214"
            role="img"
            aria-label="Flow of an analysis: geometry, as sections or a node mesh, becomes the lattice of panels and horseshoe vortices; the solve combines it with a flight condition to give the circulation; force integration turns the circulation and the condition into coefficients and loads. The lattice, influence matrices and factorization are kept between flight conditions."
        >
            <rect className={`${s.connector} ${s.dashed}`} x={157} y={8} width={326} height={124} rx={8} />
            <Box x={xs[0]} y={top} width={w} height={h} title="Geometry" detail="sections or nodes" />
            <Box x={xs[1]} y={top} width={w} height={h} title="Lattice" detail="panels, vortices" />
            <Box x={xs[2]} y={top} width={w} height={h} title="Solve" detail="circulation Γ" tone="accent" />
            <Box x={xs[3]} y={top} width={w} height={h} title="Loads" detail="coefficients" />
            {[0, 1, 2].map((i) => (
                <Arrow key={i} x1={xs[i] + w + 2} y1={mid} x2={xs[i + 1] - 3} y2={mid} />
            ))}
            <text className={s.strong} x={169} y={100}>
                Kept between conditions
            </text>
            <text className={s.small} x={169} y={118}>
                lattice, matrices, factorization
            </text>
            <Box x={xs[2]} y={152} width={w} height={h} title="Flight condition" detail="α, β, rates" />
            <Arrow x1={xs[2] + 118} y1={150} x2={xs[2] + 118} y2={top + h + 3} />
            <PathArrow
                points={[
                    [xs[2] + w + 2, 180],
                    [xs[3] + w / 2, 180],
                    [xs[3] + w / 2, top + h + 3],
                ]}
            />
        </svg>
    );
}
