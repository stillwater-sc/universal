import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import { satteri } from '@astrojs/markdown-satteri';
import { katexMath } from './src/markdown/katex-math.mjs';

export default defineConfig({
  site: 'https://stillwater-sc.github.io',
  base: '/universal',
  // LaTeX math in the docs, typeset by KaTeX at build time (see
  // src/markdown/katex-math.mjs). Only $$ ... $$ is math: on lines of its own
  // it is display math, within a line inline math. A single $ stays literal
  // text, so prices and shell prompts in prose are not turned into math.
  markdown: {
    processor: satteri({
      features: { math: { singleDollarTextMath: false } },
      mdastPlugins: [katexMath],
    }),
  },
  integrations: [
    starlight({
      title: 'Universal Numbers Library',
      description:
        'A header-only C++ template library for custom arithmetic plug-in types',
      social: [
        {
          icon: 'github',
          label: 'GitHub',
          href: 'https://github.com/stillwater-sc/universal',
        },
      ],
      // Turns the edit link on. Every page sets its own editUrl in
      // sync-content.mjs, because Starlight would join this base with the
      // generated (git-ignored) src/content/docs/ path.
      editLink: {
        baseUrl:
          'https://github.com/stillwater-sc/universal/edit/main/docs-site/',
      },
      customCss: ['katex/dist/katex.min.css', './src/styles/custom.css'],
      sidebar: [
        {
          label: 'Getting Started',
          items: [{ autogenerate: { directory: 'getting-started' } }],
        },
        {
          label: 'Number Systems',
          items: [
            {
              label: 'Guide',
              link: '/number-systems/',
            },
            {
              label: 'Integer & Fixed-Point',
              collapsed: true,
              items: [
                { label: 'integer', link: '/number-systems/integer/' },
                { label: 'fixpnt', link: '/number-systems/fixpnt/' },
                { label: 'dfixpnt', link: '/number-systems/dfixpnt/' },
                { label: 'rational', link: '/number-systems/rational/' },
                { label: 'positional', link: '/number-systems/positional/' },
              ],
            },
            {
              label: 'Configurable Floating-Point',
              collapsed: true,
              items: [
                { label: 'Standard IEEE types', link: '/number-systems/standard-types/' },
                { label: 'cfloat', link: '/number-systems/cfloat/' },
                { label: 'bfloat16', link: '/number-systems/bfloat16/' },
                { label: 'areal', link: '/number-systems/areal/' },
                { label: 'dfloat', link: '/number-systems/dfloat/' },
                { label: 'hfloat', link: '/number-systems/hfloat/' },
              ],
            },
            {
              label: 'Micro-Precision & Block-Scaled',
              collapsed: true,
              items: [
                { label: 'microfloat', link: '/number-systems/microfloat/' },
                { label: 'e8m0', link: '/number-systems/e8m0/' },
                { label: 'mxfloat', link: '/number-systems/mxfloat/' },
                { label: 'nvblock', link: '/number-systems/nvblock/' },
                { label: 'zfpblock', link: '/number-systems/zfpblock/' },
              ],
            },
            {
              label: 'Posit Family',
              collapsed: true,
              items: [
                { label: 'posit', link: '/number-systems/posit/' },
                { label: 'bposit', link: '/number-systems/bposit/' },
                { label: 'quire', link: '/number-systems/quire/' },
                { label: 'takum', link: '/number-systems/takum/' },
              ],
            },
            {
              label: 'Logarithmic Number Systems',
              collapsed: true,
              items: [
                {
                  label: 'lns',
                  collapsed: true,
                  items: [
                    { label: 'Introduction', link: '/number-systems/lns/' },
                    { label: 'Implementation', link: '/number-systems/lns-implementation/' },
                    { label: 'Add/Sub Algorithms', link: '/number-systems/lns-addsub-algorithms/' },
                    { label: 'Algorithm Tolerance', link: '/number-systems/lns-tolerance-traits/' },
                  ],
                },
                { label: 'dbns', link: '/number-systems/dbns/' },
                { label: 'lindex', link: '/number-systems/lindex/' },
              ],
            },
            {
              label: 'Interval & Uncertainty',
              collapsed: true,
              items: [
                { label: 'interval', link: '/number-systems/interval/' },
                { label: 'valid', link: '/number-systems/valid/' },
                { label: 'sorn', link: '/number-systems/sorn/' },
                { label: 'unum (Type I)', link: '/number-systems/unum/' },
                { label: 'poxel', link: '/number-systems/poxel/' },
                { label: 'unum2', link: '/number-systems/unum2/' },
                { label: 'bisection', link: '/number-systems/bisection/' },
                { label: 'faithful', link: '/number-systems/faithful/' },
              ],
            },
            {
              label: 'Extended Precision',
              collapsed: true,
              items: [
                { label: 'dd', link: '/number-systems/dd/' },
                { label: 'qd', link: '/number-systems/qd/' },
                { label: 'dd_cascade', link: '/number-systems/dd-cascade/' },
                { label: 'td_cascade', link: '/number-systems/td-cascade/' },
                { label: 'qd_cascade', link: '/number-systems/qd-cascade/' },
              ],
            },
            {
              label: 'Adaptive (Elastic) Precision',
              collapsed: true,
              items: [
                { label: 'einteger', link: '/number-systems/einteger/' },
                { label: 'edecimal', link: '/number-systems/edecimal/' },
                { label: 'erational', link: '/number-systems/erational/' },
                { label: 'efloat', link: '/number-systems/efloat/' },
                { label: 'ereal', link: '/number-systems/ereal/' },
                { label: 'elreal', link: '/number-systems/elreal/' },
              ],
            },
            { label: 'Complex', link: '/number-systems/complex/' },
          ],
        },
        {
          label: 'Exact Arithmetic',
          items: [{ autogenerate: { directory: 'exact-arithmetic' } }],
        },
        {
          label: 'ucalc',
          items: [
            { label: 'Overview', link: '/ucalc/' },
            { label: 'Worked Examples', link: '/ucalc/examples/' },
            { label: 'Step-by-Step Arithmetic', link: '/ucalc/step-by-step/' },
            { label: 'MCP Server', link: '/ucalc/mcp-server/' },
          ],
        },
        {
          label: 'Tutorials',
          items: [{ autogenerate: { directory: 'tutorials' } }],
        },
        {
          label: 'Experiments',
          items: [{ autogenerate: { directory: 'experiments' } }],
        },
        {
          label: 'Mixed Precision',
          items: [{ autogenerate: { directory: 'mixed-precision' } }],
        },
        {
          label: 'Algorithmic Details',
          items: [{ autogenerate: { directory: 'algorithmic-details' } }],
        },
        {
          label: 'Design',
          items: [{ autogenerate: { directory: 'design' } }],
        },
        {
          label: 'Assessments',
          items: [{ autogenerate: { directory: 'assessments' } }],
        },
        {
          label: 'Build & Install',
          items: [{ autogenerate: { directory: 'build' } }],
        },
        {
          label: 'Contributing',
          items: [{ autogenerate: { directory: 'contributing' } }],
        },
        {
          label: 'Resources',
          items: [{ autogenerate: { directory: 'resources' } }],
        },
        {
          // The peer sites: MTL5's generic linear algebra, and the
          // mp-numerics studies that run it in Universal's number types.
          label: 'Related',
          items: [
            {
              label: 'mp-numerics studies',
              link: 'https://stillwater-sc.github.io/mp-numerics/',
            },
            {
              label: 'MTL5 linear algebra',
              link: 'https://stillwater-sc.github.io/mtl5/',
            },
          ],
        },
        {
          // Doxygen C++ API reference, generated into public/api/ by
          // `npm run api` and served at <base>api/ (i.e. /universal/api/ on
          // Pages, /api/ in local dev). Starlight prepends the site `base` to
          // internal links, so this stays base-relative. Opens in a new tab
          // since it is a separate, fully self-contained doc tree.
          label: 'C++ API Reference (Doxygen)',
          link: '/api/',
          attrs: { target: '_blank' },
        },
      ],
    }),
  ],
});
