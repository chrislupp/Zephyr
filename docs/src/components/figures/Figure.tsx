import type { ReactNode } from "react";

/** A numbered figure on a doc page: the framed drawing and its caption. */
export default function Figure({ number, caption, children }: { number: number; caption: ReactNode; children: ReactNode }): ReactNode {
    return (
        <figure className="zm-figure">
            <div className="zm-figure__frame">{children}</div>
            <figcaption>
                <b>Figure {number}.</b> {caption}
            </figcaption>
        </figure>
    );
}
