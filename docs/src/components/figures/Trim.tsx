import type { ReactNode } from "react";
import { Arrow, Box, PathArrow, Sym, styles as s } from "./primitives";

// Figures for guide/trim: the Newton loop both solvers run, and the converged
// trim as a differentiable mapping from physical inputs to functions.

const h = 52;

/** The damped Newton iteration on analytical derivatives. */
export function TrimNewtonFigure(): ReactNode {
    const cols = [16, 234, 452];
    const w = 172;
    const rows = [20, 128, 236];
    const mid = (c: number) => c + w / 2;
    return (
        <svg
            className={s.svg}
            viewBox="0 0 640 308"
            role="img"
            aria-label="The trim loop. From the initial guess, solve the vortex lattice at the current states, form the scaled residual and test every row against its absolute and relative tolerance. If it fails, form the analytical Jacobian of the residual, take a damped Newton step with backtracking and bounds, and solve again. If it passes, the converged map is returned."
        >
            <Box x={cols[0]} y={rows[0]} width={w} title="Initial guess" detail={<><Sym base="z" sub="0" /> from configuration</>} />
            <Box x={cols[1]} y={rows[0]} width={w} title="VLM solve" detail={<>at the current <Sym base="z" /></>} />
            <Box x={cols[2]} y={rows[0]} width={w} title="Residual" detail={<><Sym base="r" />(<Sym base="p" />, <Sym base="z" />), scaled</>} />
            <Box x={cols[2]} y={rows[1]} width={w} title="Converged?" detail="abs + rel tolerance, each row" />
            <Box x={cols[1]} y={rows[1]} width={w} title="Analytical Jacobian" detail={<>∂<Sym base="r" /> / ∂<Sym base="z" /></>} />
            <Box x={cols[0]} y={rows[1]} width={w} title="Newton step" detail="backtracking, bounds" />
            <Box x={cols[2]} y={rows[2]} width={w} title="Converged map" detail="states, values, partials" tone="accent" />

            <Arrow x1={cols[0] + w} y1={rows[0] + h / 2} x2={cols[1] - 2} y2={rows[0] + h / 2} />
            <Arrow x1={cols[1] + w} y1={rows[0] + h / 2} x2={cols[2] - 2} y2={rows[0] + h / 2} />
            <Arrow x1={mid(cols[2])} y1={rows[0] + h} x2={mid(cols[2])} y2={rows[1] - 2} />
            <Arrow x1={cols[2]} y1={rows[1] + h / 2} x2={cols[1] + w + 2} y2={rows[1] + h / 2} />
            <Arrow x1={cols[1]} y1={rows[1] + h / 2} x2={cols[0] + w + 2} y2={rows[1] + h / 2} />
            <Arrow x1={mid(cols[2])} y1={rows[1] + h} x2={mid(cols[2])} y2={rows[2] - 2} className={s.connectorAccent} />
            <PathArrow
                points={[
                    [mid(cols[0]), rows[1]],
                    [mid(cols[0]), rows[0] + h + 18],
                    [mid(cols[1]), rows[0] + h + 18],
                    [mid(cols[1]), rows[0] + h + 2],
                ]}
            />
            <text className={s.small} x={cols[2] - 8} y={rows[1] + h / 2 - 8} textAnchor="end">
                no
            </text>
            <text className={s.small} x={mid(cols[2]) + 8} y={rows[1] + h + 26}>
                yes
            </text>
        </svg>
    );
}

/** Trim seen from outside: physical inputs in, functions out, exact derivatives back. */
export function TrimMappingFigure(): ReactNode {
    const inputs = ["mesh nodes", "balance targets", "external loads", "dynamic pressure", "reference quantities", "prescribed variables"];
    const listTop = 70;
    const line = 22;
    const pBox = { x: 8, y: 20, w: 178, h: 54 + inputs.length * line };
    const trim = { x: 250, y: 64, w: 150 };
    const fn = { x: 474, y: 64, w: 150 };
    const centre = trim.y + h / 2;
    const back = pBox.y + pBox.h + 34;
    return (
        <svg
            className={s.svg}
            viewBox={`0 0 640 ${back + 28}`}
            role="img"
            aria-label="Physical inputs p, namely mesh nodes, balance targets, external loads, dynamic pressure, reference quantities and prescribed operating variables, feed the trim residual r of p and z equal to zero, whose solution is the states z of p. The functions f of p and z depend on p directly and through z. compute_partials returns df/dp, which includes the trim response."
        >
            <rect className={s.boxQuiet} x={pBox.x} y={pBox.y} width={pBox.w} height={pBox.h} rx={6} />
            <text className={s.strong} x={pBox.x + 14} y={pBox.y + 26}>
                Inputs <Sym base="p" />
            </text>
            {inputs.map((name, i) => (
                <text key={name} className={s.label} x={pBox.x + 14} y={listTop + 4 + i * line}>
                    {name}
                </text>
            ))}

            <Box x={trim.x} y={trim.y} width={trim.w} title="Trim" detail={<><Sym base="r" />(<Sym base="p" />, <Sym base="z" />) = 0</>} />
            <Box x={fn.x} y={fn.y} width={fn.w} title="Functions" detail={<><Sym base="f" />(<Sym base="p" />, <Sym base="z" />)</>} />
            <Arrow x1={pBox.x + pBox.w} y1={centre} x2={trim.x - 2} y2={centre} />
            <Arrow x1={trim.x + trim.w} y1={centre} x2={fn.x - 2} y2={centre} />
            <text className={s.label} x={(trim.x + trim.w + fn.x) / 2} y={centre - 10} textAnchor="middle">
                <Sym base="z" />(<Sym base="p" />)
            </text>
            <PathArrow
                points={[
                    [pBox.x + pBox.w, centre + 70],
                    [fn.x + fn.w / 2, centre + 70],
                    [fn.x + fn.w / 2, trim.y + h + 2],
                ]}
            />
            <text className={s.small} x={(trim.x + trim.w + fn.x) / 2 - 40} y={centre + 62} textAnchor="middle">
                direct dependence
            </text>
            <text className={s.small} x={trim.x + trim.w / 2} y={trim.y - 12} textAnchor="middle">
                converged equations only
            </text>

            <PathArrow
                className={s.connectorAccent}
                points={[
                    [fn.x + fn.w / 2 + 40, trim.y + h],
                    [fn.x + fn.w / 2 + 40, back],
                    [pBox.x + pBox.w / 2, back],
                    [pBox.x + pBox.w / 2, pBox.y + pBox.h + 2],
                ]}
            />
            <text className={s.accentText} x={(pBox.x + pBox.w + fn.x) / 2 + 40} y={back - 10} textAnchor="middle">
                d<Sym base="f" /> / d<Sym base="p" />, including the trim response
            </text>
        </svg>
    );
}
