// KaTeX for the docs site's Markdown.
//
// Astro 7's default Markdown processor, Satteri, parses math itself when its
// `math` feature is on, but it does not typeset it, and remark/rehype plugins
// such as rehype-katex do not run on it. This Satteri mdast plugin replaces
// each math node with the HTML that katex.renderToString produces, at build
// time, so pages load no math script. The stylesheet and fonts come from
// katex/dist/katex.min.css, listed in customCss in astro.config.mjs.
//
// A LaTeX error does not fail the build. The formula renders in red (KaTeX's
// throwOnError: false fallback), and the build log gets a warning naming the
// file. The error is found by a strict render first: the fallback's HTML does
// not mark every error (an undefined command renders as plain red text), and
// Satteri's ctx.report() only collects a diagnostic that Astro never prints.
import katex from 'katex';
import { fileURLToPath } from 'node:url';

function render(node, ctx, displayMode) {
  const options = { displayMode, output: 'htmlAndMathml' };
  let html;
  try {
    html = katex.renderToString(node.value, { ...options, throwOnError: true });
  } catch (err) {
    if (!(err instanceof katex.ParseError)) throw err;
    const where = ctx.fileURL ? fileURLToPath(ctx.fileURL) : '(unknown file)';
    const line = node.position?.start?.line;
    console.warn(`[katex] ${where}${line ? `:${line}` : ''}: ${err.message}`);
    html = katex.renderToString(node.value, { ...options, throwOnError: false });
  }
  ctx.replaceNode(node, { type: 'html', value: html });
}

export const katexMath = {
  name: 'katex-math',
  // Node positions, so a warning can give the line.
  options: { position: true },
  // $$ ... $$ on lines of their own: display math
  math(node, ctx) {
    render(node, ctx, true);
  },
  // $$ ... $$ within a line: inline math
  inlineMath(node, ctx) {
    render(node, ctx, false);
  },
};
