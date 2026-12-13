# Putting the app online

The app is a normal single-directory Shiny app: `app.R` plus `R/` and `data/`.
Nothing in it needs a database, a server or a secret key.

**What I could and could not check.** The app has been run and tested locally
(see README), and `manifest.json` was generated with `rsconnect` 1.12.1 against
R 4.4.3 and Bioconductor 3.20. The deployment steps below are the documented
Posit workflow, but they have not been run against a live account, because
publishing needs an account that only Mahmoud can create. The exact command and the account he has
to sign up for are below.

## Option 1 - Posit Connect Cloud (recommended, free)

Posit now recommends Connect Cloud for new projects, and it deploys straight
from a GitHub repository, which this app already is.

1. Sign up at <https://connect.posit.cloud/> with the GitHub account that owns
   this repository (`mahmoudm333s7-cmd`).
2. Press **Publish** (top right). On the first publish it asks you to install
   Posit's GitHub App; allow it, because that is what lets Connect Cloud read
   the repository.
3. Choose the framework (**R / Shiny**), then pick the repository
   `mahmoudm333s7-cmd/gene-expression-explorer` and branch `main`. Free
   accounts can only publish public repositories; this one is public.
4. If it asks which file to run, the **primary file is `app.R`** at the root.
   `R/*.R` are helpers it sources; `data-raw/*.R` are rebuild scripts the app
   never runs.
5. Publish. Connect Cloud reads `manifest.json`, installs the 91 R and
   Bioconductor packages it lists, builds the app and gives you a public URL.
6. Every later push to `main` can be republished from the same screen.

The repository includes a `manifest.json` generated with
`rsconnect::writeManifest()`. Connect Cloud needs it to know which packages and
R version to build with; without it a GitHub deploy fails at the build step.
If you change the packages the app uses, regenerate it:

```r
install.packages("rsconnect")
rsconnect::writeManifest(appDir = ".")
```

Free plan: one public app, community support. No credit card needed to start.

## Option 2 - shinyapps.io

shinyapps.io still works, but note that Posit is migrating it to Connect Cloud:
free accounts are scheduled to be moved automatically from **28 January 2027**
([migration guide](https://docs.posit.co/shinyapps.io/guide/migration/)). The
free plan is 5 applications and 25 active hours per month.

One-time setup, in R on your own machine:

```r
install.packages("rsconnect")
```

Then copy the tokens from <https://www.shinyapps.io/admin/#/tokens> (they are
shown once, keep them out of the repository):

```r
rsconnect::setAccountInfo(name = "<account>", token = "<token>", secret = "<secret>")
```

Deploy from the project root:

```r
rsconnect::deployApp(appDir = ".", appName = "gene-expression-explorer")
```

`deployApp()` reads `app.R`, works out which packages are used and installs them
on the server, including the Bioconductor ones (`DESeq2`, and `apeglm` if it is
installed locally).

### Two things that will bite on a hosted server

- **Memory.** The bundled example has 63,677 genes and 8 samples; the analysis
  takes roughly 15 seconds and a few hundred MB. Free tiers are small. If the
  app is killed mid-run, that is the reason, not a bug in the code.
- **Idle timeouts.** Both platforms put an idle app to sleep. The first visitor
  after a quiet period waits for the container to start.

## Option 3 - run it yourself

```r
shiny::runApp(port = 3838, host = "0.0.0.0")
```

Anyone on the same network can then reach it at `http://<your-ip>:3838`.
