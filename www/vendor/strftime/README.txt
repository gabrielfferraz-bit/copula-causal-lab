strftime-min.js -- strftime 0.9.2 (https://github.com/samsonjs/strftime, MIT license), minified.
This is the same file that Shiny bundles for its slider widget (shiny/www/shared/strftime/). Debian/Ubuntu builds of the r-cran-shiny package
ship it as "strftime.min.js" while the page asks for "strftime-min.js", which produces a 404 in the browser console. app.R registers this copy as an
htmlDependency named "strftime" with a higher version number, which htmltools prefers over Shiny's own entry. The application itself uses only numeric
sliders, so the library is never called for date formatting.
