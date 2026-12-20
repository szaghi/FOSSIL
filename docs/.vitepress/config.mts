import { existsSync, readFileSync } from 'node:fs'
import { dirname, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'
import { withMermaid } from 'vitepress-plugin-mermaid'

const __dirname = dirname(fileURLToPath(import.meta.url))
const apiSidebarPath = resolve(__dirname, '../api/_sidebar.json')
const apiSidebar = existsSync(apiSidebarPath)
  ? JSON.parse(readFileSync(apiSidebarPath, 'utf-8'))
  : []

// one sidebar for every page but the API, in reading order: the "previous" and "next" links at the bottom of a page
// follow it, so the documentation reads from the first page to the last
const docs = [
  {
    text: 'Start here',
    items: [
      { text: 'Introduction', link: '/guide/' },
      { text: 'Installation', link: '/guide/installation' },
    ],
  },
  {
    text: 'Tutorial',
    items: [
      { text: 'Overview', link: '/manual/' },
      { text: '1. First surface', link: '/manual/tutorial/01-first-surface' },
      { text: '2. Repair', link: '/manual/tutorial/02-repair' },
      { text: '3. Manipulation', link: '/manual/tutorial/03-manipulation' },
      { text: '4. Distance and sign', link: '/manual/tutorial/04-distance' },
      { text: '5. Batched queries', link: '/manual/tutorial/05-batched' },
      { text: '6. Distance fields', link: '/manual/tutorial/06-distance-field' },
      { text: '7. 2-D curves', link: '/manual/tutorial/07-curves' },
      { text: '8. Immersed-boundary queries', link: '/manual/tutorial/08-ib-queries' },
      { text: '9. AMR tagging', link: '/manual/tutorial/09-amr-tagging' },
      { text: '10. Cut cells', link: '/manual/tutorial/10-cut-cells' },
      { text: '11. Moving bodies', link: '/manual/tutorial/11-moving-bodies' },
      { text: '12. Geometry processing', link: '/manual/tutorial/12-geometry' },
      { text: '13. Blocks and overset', link: '/manual/tutorial/13-blocks-overset' },
      { text: '14. Contact', link: '/manual/tutorial/14-contact' },
      { text: '15. Body-fitted grids', link: '/manual/tutorial/15-body-fitted' },
      { text: '16. On the GPU', link: '/manual/tutorial/16-gpu' },
    ],
  },
  {
    text: 'Recipes',
    items: [{ text: 'Cookbook', link: '/manual/cookbook' }],
  },
  {
    text: 'Reference: surfaces',
    collapsed: false,
    items: [
      { text: 'Feature map', link: '/guide/features' },
      { text: 'I/O, analysis, manipulation', link: '/guide/usage' },
      { text: 'Hole filling', link: '/guide/advanced/hole-filling' },
      { text: 'Self-intersection', link: '/guide/advanced/self-intersection' },
      { text: 'Boolean operations', link: '/guide/advanced/booleans' },
      { text: 'Mesh decimation', link: '/guide/advanced/decimate' },
      { text: 'Isotropic remeshing', link: '/guide/advanced/isotropic-remesh' },
      { text: 'Mesh smoothing', link: '/guide/advanced/smoothing' },
      { text: 'Alpha wrapping', link: '/guide/advanced/alpha-wrap' },
      { text: 'Marching cubes', link: '/guide/advanced/marching-cubes' },
      { text: 'SDF segmentation', link: '/guide/advanced/sdf-segmentation' },
      { text: 'Cotangent Laplacian', link: '/guide/advanced/cotangent-laplacian' },
      { text: 'Per-vertex curvature', link: '/guide/advanced/curvature' },
      { text: 'Mass properties', link: '/guide/advanced/mass-properties' },
      { text: 'Surface deviation', link: '/guide/advanced/surface-deviation' },
      { text: 'Feature edges', link: '/guide/advanced/feature-edges' },
      { text: 'Thickness and gaps', link: '/guide/advanced/thickness' },
      { text: 'Named patches', link: '/guide/advanced/patches' },
      { text: 'Body–body distance', link: '/guide/advanced/body-distance' },
    ],
  },
  {
    text: 'Reference: distance and signs',
    collapsed: false,
    items: [
      { text: 'Signed-distance fields', link: '/guide/advanced/distance-field' },
      { text: 'Generalized winding number', link: '/guide/advanced/winding-number' },
      { text: 'Ray queries', link: '/guide/advanced/ray-queries' },
      { text: 'Sign algorithms benchmark', link: '/guide/advanced/sign-benchmark' },
    ],
  },
  {
    text: 'Reference: immersed boundaries',
    collapsed: false,
    items: [
      { text: '2-D geometry (curves)', link: '/guide/advanced/2d-geometry' },
      { text: 'Immersed-boundary queries', link: '/guide/advanced/ib-queries' },
      { text: 'Finite-difference wall closure', link: '/guide/advanced/fd-closure' },
      { text: 'Surface loads', link: '/guide/advanced/surface-loads' },
      { text: 'AMR tagging', link: '/guide/advanced/amr-tagging' },
      { text: 'Cut-cell geometry', link: '/guide/advanced/cut-cells' },
      { text: 'Cut cells: solver support', link: '/guide/advanced/cut-solver' },
      { text: 'Curvilinear blocks', link: '/guide/advanced/curvilinear-blocks' },
      { text: 'Overset assembly', link: '/guide/advanced/overset' },
      { text: 'Moving bodies', link: '/guide/advanced/moving-bodies' },
      { text: 'Continuous collision detection', link: '/guide/advanced/collision' },
      { text: 'Body-fitted grid support', link: '/guide/advanced/body-fitted' },
    ],
  },
  {
    text: 'Reference: GPU',
    collapsed: false,
    items: [{ text: 'GPU queries', link: '/guide/advanced/device-distance' }],
  },
  {
    text: 'Reference: API companion',
    collapsed: true,
    items: [
      { text: 'Overview', link: '/guide/api/' },
      { text: 'Constants', link: '/guide/api/constants' },
      { text: 'surface_stl_object', link: '/guide/api/surface-stl-object' },
      { text: 'facet_object', link: '/guide/api/facet-object' },
      { text: 'aabb_tree_object', link: '/guide/api/aabb-tree-object' },
      { text: 'curve_object', link: '/guide/api/curve-object' },
    ],
  },
  {
    text: 'V&V: Executive Ledger',
    collapsed: false,
    items: [
      { text: 'Executive Ledger & Orders', link: '/verification/' },
      { text: 'Methodology & V&V Scope', link: '/verification/methodology' },
    ],
  },
  {
    text: 'V&V: AMOS Oracles',
    collapsed: true,
    items: [
      { text: 'AMOS Suite Overview', link: '/verification/amos' },
      { text: 'AM1 3-D Geometry, Cut-Cells & Closures', link: '/verification/amos-geometry-closure' },
      { text: 'AM2 3-D Viscous/Heat IB Loads & Roache GCI', link: '/verification/amos-ib-loads' },
    ],
  },
  {
    text: 'V&V: Internal Suite',
    collapsed: true,
    items: [
      { text: 'Internal Analytical & Validation Suite', link: '/verification/internal' },
    ],
  },
  {
    text: 'V&V: Contracts & Regression',
    collapsed: true,
    items: [
      { text: 'Exact Predicates, Goldens, GPU & CI Gates', link: '/verification/contracts' },
    ],
  },
  {
    text: 'Project',
    items: [
      { text: 'Changelog', link: '/guide/changelog' },
      { text: 'Upgrading to 3.0', link: '/guide/upgrading-3' },
      { text: 'Contributing', link: '/guide/contributing' },
    ],
  },
]

const config = withMermaid({
  title: 'FOSSIL',
  description: 'FOrtran Surfaces, Solids, Immersed boundaries and Level sets: the geometry of complex bodies for simulation codes, in pure Fortran.',
  base: '/FOSSIL/',
  srcExclude: ['ford.md', '**/_tables/**'],
  router: {
    prefetchLinks: false,
  },
  head: [
    ['link', { rel: 'icon', type: 'image/svg+xml', href: '/FOSSIL/favicon.svg' }],
    ['link', { rel: 'icon', type: 'image/png', sizes: '32x32', href: '/FOSSIL/favicon-32.png' }],
    ['link', { rel: 'icon', type: 'image/png', sizes: '16x16', href: '/FOSSIL/favicon-16.png' }],
    ['link', { rel: 'apple-touch-icon', sizes: '180x180', href: '/FOSSIL/apple-touch-icon.png' }],
  ],
  // the Open Graph card: the preview social sites and chats show for a link to these pages; the image,
  // docs/public/og.png, is made by scripts/og_card.py (and is also the GitHub social preview)
  transformHead({ pageData, siteData }) {
    const site = `https://szaghi.github.io${siteData.base}`
    const page = pageData.relativePath.replace(/(^|\/)index\.md$/, '$1').replace(/\.md$/, '.html')
    const title = pageData.title && pageData.title !== siteData.title ? `${pageData.title} | ${siteData.title}` : siteData.title
    return [
      ['meta', { property: 'og:type', content: 'website' }],
      ['meta', { property: 'og:site_name', content: siteData.title }],
      ['meta', { property: 'og:title', content: title }],
      ['meta', { property: 'og:description', content: pageData.description || siteData.description }],
      ['meta', { property: 'og:url', content: site + page }],
      ['meta', { property: 'og:image', content: `${site}og.png` }],
      ['meta', { property: 'og:image:width', content: '1280' }],
      ['meta', { property: 'og:image:height', content: '640' }],
      ['meta', { property: 'og:image:alt', content: `${siteData.title}: ${siteData.description}` }],
      ['meta', { name: 'twitter:card', content: 'summary_large_image' }],
    ]
  },
  markdown: {
    math: true,
    languages: ['fortran-free-form', 'fortran-fixed-form'],
    languageAlias: {
      'fortran': 'fortran-free-form',
      'f90': 'fortran-free-form',
      'f95': 'fortran-free-form',
      'f03': 'fortran-free-form',
      'f08': 'fortran-free-form',
      'f77': 'fortran-fixed-form',
    },
  },
  themeConfig: {
    logo: { light: '/favicon.svg', dark: '/favicon-dark.svg', alt: 'FOSSIL logo' },
    socialLinks: [{ icon: 'github', link: 'https://github.com/szaghi/FOSSIL' }],
    nav: [
      { text: 'Home', link: '/' },
      { text: 'Start here', link: '/guide/', activeMatch: '^/guide/(index|installation)?$' },
      { text: 'Tutorial', link: '/manual/tutorial/01-first-surface', activeMatch: '^/manual/(index|tutorial/)' },
      { text: 'Cookbook', link: '/manual/cookbook', activeMatch: '^/manual/cookbook' },
      { text: 'Reference', link: '/guide/features', activeMatch: '^/guide/(features|usage|advanced/|api/)' },
      { text: 'V&V', link: '/verification/', activeMatch: '^/verification/' },
      { text: 'API', link: '/api/', activeMatch: '^/api/' },
      {
        text: 'Project',
        items: [
          { text: 'Changelog', link: '/guide/changelog' },
          { text: 'Upgrading to 3.0', link: '/guide/upgrading-3' },
          { text: 'Contributing', link: '/guide/contributing' },
        ],
      },
    ],
    sidebar: {
      '/guide/': docs,
      '/manual/': docs,
      '/verification/': docs,
      '/api/': [
        {
          text: 'API Reference',
          items: [
            { text: 'Overview', link: '/api/' },
          ],
        },
        ...apiSidebar,
      ],
    },
    search: {
      provider: 'local',
    },
  },
  mermaid: {},
  vite: {
    // es2022: esbuild >=0.28 and mermaid 11.16+ reject vite 5's default es2020/safari14 target in both build and dev pre-bundling
    esbuild: {
      target: 'es2022',
    },
    optimizeDeps: {
      include: ['mermaid', 'fastdom', 'cytoscape-fcose'],
      esbuildOptions: {
        target: 'es2022',
      },
    },
    build: {
      target: 'es2022',
    },
  },
})

// vitepress-plugin-mermaid 2.0.17 injects 'debug' into optimizeDeps.include, dropped by mermaid 11.16+
if (config.vite?.optimizeDeps?.include) {
  config.vite.optimizeDeps.include = config.vite.optimizeDeps.include.filter((d) => d !== 'debug')
}

export default config
