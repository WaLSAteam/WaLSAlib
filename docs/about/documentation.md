# Building the Documentation

Use **Python 3.12 or newer** for the pinned documentation toolchain. The library itself supports Python 3.10. From the repository root:

```bash
python3.12 -m venv .venv-docs
source .venv-docs/bin/activate
pip install -r requirements-docs.txt
python -m mkdocs build --strict
python -m mkdocs serve --dev-addr 127.0.0.1:8000
```

On Windows, activate with `.venv-docs\Scripts\Activate.ps1` in PowerShell. Open [http://127.0.0.1:8000](http://127.0.0.1:8000) while the preview command runs; stop it with Ctrl+C.

## Versioned documentation preview

To preview the version selector, build from a full checkout with the release tags:

```bash
python tools/build_versioned_docs.py
python -m http.server 8000 --bind 127.0.0.1 --directory site-versions
```

Open [http://127.0.0.1:8000/](http://127.0.0.1:8000/). The website opens the current version by default. Choose an earlier release using the version menu beside the project name. The logo and Home return to the current version. Stop the server with Ctrl+C.

## Theme and Page Sources

The site uses the **bundled WaLSAtools theme**. Documentation content uses a blue accent stylesheet. Page navigation uses full document loads. The homepage uses a white background, dark header text, blue accents, and outlined module cards. Its stylesheet loads only on that page; documentation pages retain the shared dark header and footer. The Python indicator is static.

- `mkdocs.yml` sets navigation and build options.
- `docs/theme/` contains the reference templates, CSS, scripts, icons, and original notices.
- `docs/assets/stylesheets/homepage.css` controls the homepage; `library.css` adds space above page footers, and `content-accent.css` sets the documentation’s blue accents.
- Page Markdown is organised under `getting-started/`, `modules/`, `examples/`, `reference/`, and `about/`.
- `docs/hooks/reference.py` generates the parameter/default tables from Python source without importing scientific packages. It also supplies the documentation version from `pyproject.toml` to the page text and repository-link header.

## Repository Examples

LineFit pages display the original notebooks’ saved PNG outputs. Complete notebooks are served directly from their `examples/` folders as downloads; the page displays their code cells and saved figures. `docs/examples/source/linefit-provenance.json` records notebook, source-extract and figure hashes. Each page retains access to the original notebook notices.

The SoFT notebook uses a synthetic moving feature with the WaLSAlib interface. Its download is `docs/examples/source/soft-basic-usage.ipynb`; `soft-notebooks-provenance.json` records its hashes and upstream source attribution. The GPLv3 licence accompanies it.

BrightPoints and pore-example pages use saved figures, notebook downloads, code and attribution notes in the same way. Their manifests are `brightpoints-provenance.json` and `boundary-provenance.json`; these also record hashes of the example data.

After a notebook change, select the environment containing the local WaLSAlib installation, restart its kernel, run its cells in order and save the notebook with its figures. Then refresh the documentation extracts:

```bash
python docs/hooks/prepare_examples.py
python -m mkdocs build --strict
```

The build validates the recorded notebook, source and figure hashes against local files and uses the notebooks’ saved outputs. Build from a full source checkout containing `examples/LineFit_Frontiers/`, `examples/SoFT/`, `examples/BrightPoints/` and `examples/ConvexHull_SolarPore/`. Retain the accompanying data so their provenance hashes can be checked.

## Publishing at lib.WaLSA.tools

The production address is **[https://lib.WaLSA.tools/](https://lib.WaLSA.tools/)**. `site_url` in `mkdocs.yml` supplies the canonical address and sitemap URLs. The workflow in `.github/workflows/docs.yml` builds versioned documentation for pull requests and publishes the current documentation and release archives using GitHub Pages after updates to `main` or release tags. It uses Python 3.12 and the pinned documentation requirements; the scientific dependencies are not needed to build the website.

### One-time GitHub and DNS setup

1. In the **WaLSAteam organisation’s Settings → Pages**, check whether `WaLSA.tools` is verified. Verification of that domain also covers `lib.WaLSA.tools`. If necessary, follow GitHub’s domain verification instructions and retain the TXT record GitHub provides.
2. Open **WaLSAteam/WaLSAlib → Settings → Pages** and choose **GitHub Actions** as the publishing source. The repository already supplies its own workflow; no template workflow is needed.
3. Set **Custom domain** to `lib.WaLSA.tools` and save it before configuring DNS.
4. In Cloudflare, open the DNS records for `WaLSA.tools` and add or update this record:

   | Setting | Value |
   | :-- | :-- |
   | Type | `CNAME` |
   | Name | `lib` |
   | Target | `WaLSAteam.github.io` |
   | Proxy status | **DNS only** (grey cloud) |
   | TTL | Auto |

   The target is a hostname, without `https://` or a repository path. Replace only conflicting records for `lib`; keep the records serving the existing WaLSAtools website.
5. Check the DNS result and the check in GitHub’s Pages settings. DNS propagation can take up to 24 hours:

   ```bash
   dig +noall +answer lib.WaLSA.tools CNAME
   ```

   The result should point to `WaLSAteam.github.io.`. Once GitHub has issued the certificate, enable **Enforce HTTPS**.

The custom domain is configured in GitHub’s repository settings. With this Actions deployment, GitHub does not require a repository `CNAME` file.

See GitHub’s guides for [custom domains](https://docs.github.com/en/pages/configuring-a-custom-domain-for-your-github-pages-site/managing-a-custom-domain-for-your-github-pages-site), [domain verification](https://docs.github.com/en/pages/configuring-a-custom-domain-for-your-github-pages-site/verifying-your-custom-domain-for-github-pages), and [Pages workflows](https://docs.github.com/en/pages/getting-started-with-github-pages/using-custom-workflows-with-github-pages).

### Publish documentation updates

Create a documentation branch from an updated `main`, edit the relevant sources, and run `python -m mkdocs build --strict`. Review and commit only the intended changes, then open a pull request into `main`.

The **Documentation / Build documentation** check must pass. Merge the reviewed pull request, then open **Actions → Documentation** and confirm that **Build documentation** and **Publish documentation** succeed. Approve the `github-pages` deployment if required. Its deployment rules must allow the `main` branch and release tags matching `v*`.

Documentation updates do not require a package version change, release tag, or PyPI upload. The current website follows the version in the source checkout. Release tags supply the earlier numbered documentation. The README embedded in an existing PyPI distribution remains the text packaged for that release; it is refreshed by a subsequent package release.

Open [https://lib.WaLSA.tools/](https://lib.WaLSA.tools/) and check the homepage, an interior page, a notebook download, and the README’s documentation link. The README screenshot is stored in `docs/images/misc/WaLSAlib_documentation_screenshot.png`.

### Later updates

Edit the Markdown, navigation, or theme files, run the strict local build, and submit a pull request. Each merge into `main` rebuilds the published website, and release tags add numbered documentation. Releases from v1.1.1 onwards have complete website documentation. Generated files in `site/` and `site-versions/` remain local and should not be committed. A separate `gh-pages` branch and a personal access token are not needed.
