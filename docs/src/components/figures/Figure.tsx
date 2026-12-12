import type { ReactNode } from "react";

/**
 * A numbered figure on a doc page: the framed drawing and its caption. The
 * frame scrolls a drawing wider than the page; `overlay` turns that off for a
 * drawing whose tooltips have to be able to leave the frame.
 */
export default function Figure({ number, caption, overlay = false, children }: { number: number; caption: ReactNode; overlay?: boolean; children: ReactNode }): ReactNode {
    return (
        <figure className="zm-figure">
            <div className={overlay ? "zm-figure__frame zm-figure__frame--overlay" : "zm-figure__frame"}>{children}</div>
            <figcaption>
                <b>Figure {number}.</b> {caption}
            </figcaption>
        </figure>
    );
}
