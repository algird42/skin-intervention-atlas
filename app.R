# Entry point for Posit Connect Cloud (deploys the whole repository, so app/ can read ../data).
# Locally: shiny::runApp() from the repository root, or shiny::runApp("app").
shiny::shinyAppDir("app")
