# Convenience entry point for environments that expect app.R.
source("global.R", local = FALSE)
ui <- source("ui.R", local = TRUE)$value
server <- source("server.R", local = TRUE)$value
shiny::shinyApp(ui, server)

