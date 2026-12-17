import type { ReactNode } from "react";
import { Arrow, Drawing, Sym, bounds, outline, planPoints, styles as s, type Quad, type View } from "./primitives";

// A plan view of one or more lattice surfaces: span across, chordwise aft down
// the page, freestream from the top. Shared by the example figures.

export type PlanSurface = {
    nx: number;
    ny: number;
    panels: Quad[];
    /** Per-panel fill, or a class name per panel; plain lattice lines otherwise. */
    fill?: (panel: Quad, index: number) => string | undefined;
    highlight?: (panel: Quad, index: number) => boolean;
    ghost?: boolean;
};

type LatticePlanProps = {
    surfaces: PlanSurface[];
    ariaLabel: string;
    width?: number;
    margin?: [number, number, number, number];
    maxHeight?: number;
    /** Spanwise station of the freestream arrow; none when omitted. */
    freestreamAt?: number;
    extent?: { u: [number, number]; v: [number, number] };
    children?: (view: View) => ReactNode;
};

export default function LatticePlan({
    surfaces,
    ariaLabel,
    width = 640,
    margin = [56, 24, 40, 24],
    maxHeight,
    freestreamAt,
    extent,
    children,
}: LatticePlanProps): ReactNode {
    const all = surfaces.flatMap((surface) => surface.panels);
    const [x0, x1, y0, y1] = bounds(all);
    const u = extent?.u ?? [y0, y1];
    const v = extent?.v ?? [x0, x1];
    return (
        <Drawing u={u} v={v} width={width} margin={margin} maxHeight={maxHeight} ariaLabel={ariaLabel}>
            {(view) => (
                <g>
                    {surfaces.map((surface, k) => (
                        <g key={k}>
                            {surface.panels.map((quad, index) => {
                                const fill = surface.fill?.(quad, index);
                                const lit = surface.highlight?.(quad, index);
                                return (
                                    <polygon
                                        key={index}
                                        className={surface.ghost ? s.ghost : lit ? s.highlight : fill ? s.panelFilled : s.panel}
                                        style={fill && !lit ? { fill } : undefined}
                                        points={planPoints(view, quad)}
                                    />
                                );
                            })}
                            {!surface.ghost && <polygon className={s.outline} points={outline(view, surface)} />}
                        </g>
                    ))}
                    {freestreamAt !== undefined && (
                        <g>
                            <Arrow x1={view.u(freestreamAt)} y1={8} x2={view.u(freestreamAt)} y2={view.v(v[0]) - 8} className={s.ink} />
                            <text className={s.label} x={view.u(freestreamAt) + 10} y={26}>
                                <Sym base="V" sub="∞" />
                            </text>
                        </g>
                    )}
                    {children?.(view)}
                </g>
            )}
        </Drawing>
    );
}

/** A labelled point marker on a plan view: a ring with a cross. */
export function PointMark({ view, x, y, label, anchor = "start", dy = 0, accent = false }: { view: View; x: number; y: number; label?: ReactNode; anchor?: "start" | "end" | "middle"; dy?: number; accent?: boolean }): ReactNode {
    const [px, py] = view.at(y, x);
    const tone = accent ? s.accent : s.ink;
    return (
        <g>
            <circle className={`${tone} ${s.surfaceFill}`} cx={px} cy={py} r={5} />
            <line className={tone} x1={px - 5} x2={px + 5} y1={py} y2={py} />
            <line className={tone} x1={px} x2={px} y1={py - 5} y2={py + 5} />
            {label && (
                <text className={accent ? s.accentText : s.strong} x={px + (anchor === "end" ? -10 : anchor === "start" ? 10 : 0)} y={py + 4.5 + dy} textAnchor={anchor}>
                    {label}
                </text>
            )}
        </g>
    );
}
