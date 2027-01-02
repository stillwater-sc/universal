// KaTeX for the docs site's Markdown.
//
// Astro 7's default Markdown processor, Satteri, parses math itself when its
// `math` feature is on, but it does not typeset it, and remark/rehype plugins
// such as rehype-katex do not run on it. This Satteri mdast plugin replaces
// each math node with the HTML that katex.renderToString produces, at build
// time, so pages load no math script. The stylesheet and fonts come from
// katex/dist/katex.min.css, listed in customCss in astro.config.mjs.
//
// A LaTeX error does not fail the build: KaTeX renders the offending source in
// red (throwOnError: false), and the build log gets a warning naming the page.
import katex from 'katex';

function render(node, ctx, displayMode) {
  const html = katex.renderToString(node.value, {
    displayMode,
    throwOnError: false,
    output: 'htmlAndMathml',
  });
  if (html.includes('katex-error')) {
    ctx.report({ message: `KaTeX could not parse: ${node.value}`, node, severity: 'warning' });
  }
  ctx.replaceNode(node, { type: 'html', value: html });
}

export const katexMath = {
  name: 'katex-math',
  // $$ ... $$ on lines of their own: display math
  math(node, ctx) {
    render(node, ctx, true);
  },
  // $$ ... $$ within a line: inline math
  inlineMath(node, ctx) {
    render(node, ctx, false);
  },
};
