# Updating the XeniumFlow Home page and Manual

The Home page follows the content structure of the supplied ScRDAVis Home page:
introduction, numbered analysis modules, outputs, online/local/GitHub launch,
usage, citation and developer credits. Module descriptions reflect XeniumFlow
features; ScRDAVis-only analyses are not advertised here.

## Editable content

Edit config/site_content.json, save valid UTF-8 JSON, then restart the application.
Existing sessions must reconnect to see the new content.

The credits object controls both Home and About:

- developed_by and maintained_by: names or team descriptions. Initial values
  match the names on the supplied ScRDAVis Home page, as requested.
- affiliation and contact_email: replace the pending affiliation and blank email
  with confirmed details.
- website_url: optional HTTPS laboratory/developer website.
- github_url: optional HTTPS repository URL in the form
  https://github.com/OWNER/REPOSITORY. Configuring this updates the link,
  clone command and R runGitHub example. It does not publish a repository.
- deployment_url: optional HTTPS URL of an actual hosted XeniumFlow instance.
- citation: optional confirmed XeniumFlow publication/citation text. The ScRDAVis
  paper is not automatically presented as an XeniumFlow publication.

Leave unknown links empty. Empty links show explanatory text, not broken buttons
or invented URLs. No affiliation, contact, publication or hosted address is inferred.

## Update the Manual menu

The manual object contains status, intro and an ordered sections array. Reorder
the array to reorder the visible menu. Replace the starter topics when the final
menu is supplied. Each topic has this format:

~~~json
{
  "id": "import-qc",
  "title": "Data import and QC",
  "module": "data",
  "paragraphs": [
    "An introductory paragraph."
  ],
  "steps": [
    "First instruction.",
    "Second instruction."
  ],
  "images": [
    {
      "src": "manual/import-qc.jpg",
      "alt": "QC distributions for the two example tissue sections",
      "caption": "Figure 1. Inspect sample-level QC before applying thresholds."
    }
  ]
}
~~~

IDs must be unique lowercase identifiers with letters, numbers and hyphens.
The module field controls the Open related module button. Valid module IDs:

~~~text
data preprocess cluster spatial roi markers geneplots condition annotation
spstats niches trajectory communication network enrichment gsea pathway
downloads console session
~~~

Paragraphs and steps are arrays of plain text, not raw HTML. Use an empty array
for either if not needed. Each section must have an images array; leave it empty
until its screenshots are ready. The status banner is deliberately editable so
the draft label can be replaced when the manual is complete.

## Add screenshots later

1. Put browser-compatible PNG, JPG/JPEG or WebP files under www/manual/.
2. Use simple filenames with letters, numbers, underscores, hyphens and dots;
   subdirectories are supported. Avoid spaces and parent-directory paths.
3. Add entries to the topic's images array. Paths start with manual/, not www/.
4. Provide meaningful alt text and a caption (caption can be empty).
5. Restart the app and inspect the Manual.

Images are responsive and lazy-loaded. Missing files produce a visible
screenshot-pending notice instead of a broken image. A section with no images
shows an explicit placeholder. TIFF microscopy files should be exported as
browser-compatible screenshots before being used in this documentation.

Use only de-identified screenshots appropriate for all visitors: Shiny serves
www assets to application clients. External image URLs and paths outside
www/manual/ are not accepted. Symlinks pointing outside that directory are not
rendered by the Manual helper.

## Code and tests

R/home_manual.R contains the module catalog, installation instructions and UI
helpers. www/xsdavis.css styles them. Navigation only changes the active tab;
it does not launch an analysis or install software.

The visitor counter remains the existing locked, persistent session counter:
one increment per new Shiny session, not per tab visit or module click. It is
shown twice on Home without double counting. It is not a unique-person count.
The default file is data/visitor_count.txt; XS_DAVIS_VISITOR_FILE can override it.

Run focused checks from the project root:

~~~sh
Rscript tests/regression_home_manual.R
Rscript tests/smoke_local_http.R
node tests/regression_browser_handlers.js
~~~

Tests use temporary visitor files, not the application's existing count. The
Home/Manual regression is also included in scripts/run_tests.R. A real-browser
check is still needed for final layout, keyboard navigation and new screenshots.
