# =============================================================================
# SI-x PRISM predictions vs. first observed leaf / bloom dates
# Shiny + leaflet replacement for the Tableau Public dashboard
# =============================================================================

library(shiny)
library(leaflet)
library(plotly)

# ---- Settings ----------------------------------------------------------------

DATA_FILE       <- "PRISM-Predictions-Allyears-20261211.csv"

# Defaults on first load 
# Year defaults to the most recent year in the data.
DEFAULT_SPECIES <- "Red Rothomagensis lilac"
DEFAULT_PHASE   <- "Leaf"

# Map colors are capped at +/- this many days so that the typical
# differences (most within +/- 15 days) are not all the same yellow.
COLOR_LIMIT     <- 30

# Plain-language nouns for each phenophase (used in titles and hover text)
PHASE_NOUN <- c(Leaf = "leaves", Bloom = "flowers")

# Tableau-like palette
TAB_GREEN <- "#59A14F"
TAB_TEXT  <- "#333333"
TAB_GREY  <- "#666666"

# ---- Data -------------------------------------------------------------------

dat <- read.csv(DATA_FILE, stringsAsFactors = FALSE, check.names = FALSE)

dat$year      <- as.integer(dat$first_yes_year)
dat$obs_doy   <- as.integer(dat$first_yes_doy)
dat$pred_doy  <- as.integer(round(dat$Pred))
# ObsMinusPred = first observed day of year - PRISM-predicted day of year
# (positive = first observed LATER than predicted; negative = EARLIER)
dat$diff      <- as.numeric(dat$ObsMinusPred)
dat$abs_diff  <- abs(dat$diff)

dat$obs_date  <- as.Date(sprintf("%d-%02d-%02d", dat$first_yes_year,
                                 dat$first_yes_month, dat$first_yes_day))
dat$pred_date <- as.Date(paste0(dat$year, "-01-01")) + dat$pred_doy - 1

species_choices <- unique(dat$common_name)
species_choices <- species_choices[order(tolower(species_choices))]
phase_choices   <- sort(unique(dat$Phenophase))
years_desc      <- sort(unique(dat$year), decreasing = TRUE)
year_choices    <- c("All years" = "all", setNames(years_desc, years_desc))
default_year    <- as.character(max(dat$year))

prior_no_max    <- ceiling(max(dat$numdays_since_prior_no, na.rm = TRUE))
abs_diff_max    <- ceiling(max(dat$abs_diff, na.rm = TRUE))

# Hover text for each observation (built once)
fmt_date <- function(x) format(x, "%b %d, %Y")
noun_for <- function(phase) ifelse(phase %in% names(PHASE_NOUN), PHASE_NOUN[phase], tolower(phase))
dat$hover <- sprintf(
  paste0(
    "<b>%s</b> &middot; %s<br/>",
    "Site %s (%s) &middot; %s m elevation<br/>",
    "Individual %s<br/>",
    "<hr style='margin:4px 0'/>",
    "First observed with %s: <b>%s</b> (DOY %s)<br/>",
    "PRISM-predicted: <b>%s</b> (DOY %s)<br/>",
    "Observed &minus; predicted: <b>%+d days</b><br/>",
    "Days since prior &ldquo;No&rdquo;: %s"
  ),
  dat$common_name, dat$phenophase_description,
  dat$site_id, dat$state, dat$elevation_in_meters,
  dat$individual_id,
  noun_for(dat$Phenophase), fmt_date(dat$obs_date), dat$obs_doy,
  fmt_date(dat$pred_date), dat$pred_doy,
  as.integer(dat$diff),
  ifelse(is.na(dat$numdays_since_prior_no), "n/a",
         format(dat$numdays_since_prior_no))
)

# ---- Helpers ----------------------------------------------------------------

diff_pal   <- colorNumeric("RdYlGn", domain = c(-COLOR_LIMIT, COLOR_LIMIT))
clamp      <- function(x) pmax(pmin(x, COLOR_LIMIT), -COLOR_LIMIT)
radius_for <- function(d) 3 + 1.6 * sqrt(abs(d))

# Legend labels with "<" and ">" on the ends, since values beyond the
# color limit share the end colors
legend_labels <- function(type, cuts, p) {
  lab <- format(cuts, trim = TRUE)
  lab[cuts <= -COLOR_LIMIT] <- paste0("< ", -COLOR_LIMIT)
  lab[cuts >=  COLOR_LIMIT] <- paste0("> ", COLOR_LIMIT)
  lab
}

# "a", "a and b", "a, b, and c"
join_words <- function(x) {
  n <- length(x)
  if (n == 0) return("")
  if (n == 1) return(x)
  if (n == 2) return(paste(x, collapse = " and "))
  paste0(paste(x[-n], collapse = ", "), ", and ", x[n])
}

size_legend_html <- function() {
  vals <- c(0, 10, 30, 60, 100)
  rows <- vapply(vals, function(v) {
    r <- radius_for(v)
    sprintf(
      "<div class='size-row'><span class='size-dot' style='width:%1$.0fpx;height:%1$.0fpx'></span><span>%2$s</span></div>",
      2 * r, if (v == 0) "0" else paste0("&plusmn;", v)
    )
  }, character(1))
  paste0("<div class='size-legend'><div class='legend-title'>|Obs &minus; Pred| (days)</div>",
         paste(rows, collapse = ""), "</div>")
}

# Clickable "i" that expands an explanation (no JavaScript needed)
info_icon <- function(text) {
  tags$details(class = "info",
               tags$summary(title = "What is this?", "i"),
               div(class = "info-text", HTML(text)))
}

stat_block <- function(label, value, info) {
  div(class = "stat",
      div(class = "stat-label", label, info_icon(info)),
      div(class = "stat-value", value))
}

STAT_INFO <- list(
  mae  = paste0("Average number of days between the PRISM-predicted date and the date ",
                "leaves or flowers were first observed, ignoring whether the observation ",
                "came early or late. Smaller is better."),
  rmse = paste0("Like the mean absolute error, but large misses count more heavily. ",
                "In days. When it is much larger than the mean absolute error, a few ",
                "observations are far from their predictions."),
  bias = paste0("Average of (first observed &minus; predicted), in days. ",
                "Positive: leaves or flowers were, on average, first observed <i>later</i> ",
                "than predicted. Negative: <i>earlier</i> than predicted. Near 0: no ",
                "consistent early or late tendency."),
  nobs = paste0("Number of plant &times; phenophase &times; year records that match the ",
                "current filters. Each is one plant's first &ldquo;yes&rdquo; for leaves ",
                "or flowers in a year."),
  nsit = "Number of distinct Nature's Notebook sites among those records."
)

# ---- UI ---------------------------------------------------------------------

css <- sprintf("
  body { font-family: 'Benton Sans', 'Tableau Book', Arial, Helvetica, sans-serif;
         color: %1$s; background: #fff; font-size: 12px; }
  .container-fluid { max-width: 1250px; padding: 10px 14px; }
  .dash { display: grid; grid-template-columns: 170px minmax(0, 1fr) 260px;
          grid-template-areas: 'stats map filters' '. charts charts' '. about about';
          column-gap: 14px; row-gap: 6px; align-items: start; }
  .stats-col  { grid-area: stats; }
  .map-col    { grid-area: map; }
  .filters    { grid-area: filters; }
  .charts-row { grid-area: charts; display: grid;
                grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 18px; }
  .about      { grid-area: about; }
  @media (max-width: 950px) {
    .dash { grid-template-columns: 1fr;
            grid-template-areas: 'map' 'stats' 'filters' 'charts' 'about'; }
    .charts-row { grid-template-columns: 1fr; }
  }

  /* Left KPI column, styled like the Tableau text sheets */
  .stat { margin-bottom: 24px; }
  .stat-label { font-size: 12px; color: %1$s; line-height: 1.35; }
  .stat-value { font-size: 12px; color: %1$s; text-align: right; margin-top: 6px; }

  /* Clickable info icon */
  details.info { display: inline; }
  details.info > summary { display: inline-block; list-style: none; cursor: pointer;
         width: 14px; height: 14px; line-height: 13px; margin-left: 4px;
         border: 1px solid #9a9a9a; border-radius: 50%%; text-align: center;
         font-size: 10px; font-style: italic; font-family: Georgia, serif;
         color: #777; vertical-align: 1px; user-select: none; }
  details.info > summary::-webkit-details-marker { display: none; }
  details.info[open] > summary { background: #777; color: #fff; border-color: #777; }
  details.info .info-text { display: block; margin: 5px 0 2px 0; padding: 6px 8px;
         background: #f5f5f5; border-left: 3px solid #bbb; font-size: 11px;
         line-height: 1.4; color: %2$s; }

  /* Sheet titles */
  .sheet-title { font-size: 15px; color: %2$s; margin: 2px 0 8px 0; line-height: 1.35; }
  .sheet-title b { color: %1$s; font-weight: 600; }
  .chart-title { font-size: 13px; color: %2$s; margin: 8px 0 4px 0; }
  .chart-title b { color: %1$s; font-weight: 600; }
  #map { border: 1px solid #e3e3e3; }

  /* Right filter column */
  .filters label.control-label { font-size: 12px; font-weight: normal;
         color: %1$s; margin-bottom: 3px; }
  .filters .form-group { margin-bottom: 14px; }
  .filters .shiny-input-checkboxgroup label ~ .shiny-options-group { margin-top: 3px !important; }
  .filters .checkbox { margin: 0 0 3px 0 !important; }
  .filters .checkbox label { font-size: 12px; color: %2$s; min-height: 16px; }
  .filters .checkbox input[type=checkbox] { margin-top: 1px; }
  .filters select { font-size: 12px; min-height: 26px; padding: 3px 6px;
         border-radius: 0; border-color: #bbb; box-shadow: none; }
  .filters .irs--shiny .irs-bar { background: #8c8c8c; border-color: #8c8c8c; }
  .filters .irs--shiny .irs-handle { border-color: #8c8c8c; }
  .filters .irs--shiny .irs-from, .filters .irs--shiny .irs-to,
  .filters .irs--shiny .irs-single { background: #8c8c8c; }

  /* Map legends */
  .size-legend { font-size: 11px; color: %1$s; }
  .legend-title { margin-bottom: 4px; }
  .size-row { display: flex; align-items: center; gap: 6px; margin: 2px 0; }
  .size-dot { display: inline-block; border-radius: 50%%; background: #c8c8c8;
              border: 1px solid #9a9a9a; }
  .leaflet .legend { font-size: 11px; color: %1$s; }
  .nodata { background: rgba(255,255,255,0.95); padding: 6px 10px; font-size: 13px; }
  .about { font-size: 11px; color: %2$s; border-top: 1px solid #e3e3e3;
           padding-top: 8px; margin-top: 8px; line-height: 1.45; }
", TAB_TEXT, TAB_GREY)

ui <- fluidPage(
  title = "SI-x PRISM predictions vs. first observations",
  tags$head(tags$style(HTML(css))),

  div(class = "dash",

    # ---- Left: summary statistics ----
    div(class = "stats-col", uiOutput("stats")),

    # ---- Center: map ----
    div(class = "map-col",
      div(class = "sheet-title", uiOutput("map_title", inline = TRUE)),
      leafletOutput("map", height = 450)
    ),

    # ---- Right: filters ----
    div(class = "filters",
      selectInput("year", "Year", choices = year_choices,
                  selected = default_year, selectize = FALSE),
      checkboxGroupInput("species", "Common Name", choices = species_choices,
                         selected = DEFAULT_SPECIES),
      checkboxGroupInput("phase", "Phenophase", choices = phase_choices,
                         selected = DEFAULT_PHASE),
      sliderInput("prior_no",
                  HTML("Days between prior &ldquo;No&rdquo; and first reported &ldquo;Yes&rdquo; (only relevant 2009+)"),
                  min = 1, max = prior_no_max, value = c(1, prior_no_max),
                  step = 1, ticks = FALSE),
      checkboxInput("keep_na_prior",
                    "Include records with no prior “No” (incl. all pre-2009)",
                    value = TRUE),
      sliderInput("outlier", "Remove outliers: |Observed − Predicted| (days) up to",
                  min = 0, max = abs_diff_max, value = abs_diff_max,
                  step = 1, ticks = FALSE)
    ),

    # ---- Bottom row: histogram and scatterplot, equal width ----
    div(class = "charts-row",
      div(
        div(class = "chart-title", uiOutput("hist_title", inline = TRUE)),
        plotlyOutput("hist", height = 340)
      ),
      div(
        div(class = "chart-title", uiOutput("scatter_title", inline = TRUE)),
        plotlyOutput("scatter", height = 340)
      )
    ),

    div(class = "about",
      HTML(paste0(
        "<b>What is shown.</b> Each record is one plant's <i>first observation</i> of leaves or ",
        "flowers in a year &mdash; the first &ldquo;yes&rdquo; reported to Nature's Notebook ",
        "(USA National Phenology Network) &mdash; compared with the date predicted by the ",
        "Extended Spring Indices (SI-x) model run with PRISM daily temperatures. ",
        "<b>Observed &minus; Predicted</b> is positive when leaves or flowers were first observed ",
        "<i>later</i> than predicted and negative when first observed <i>earlier</i>. ",
        "A first observation is not necessarily the true date leaves or flowers appeared: ",
        "they may have appeared any time after the observer's previous &ldquo;no&rdquo;. ",
        "The &ldquo;days between prior No and first Yes&rdquo; filter limits how wide that window can be. ",
        "All three displays use the records that match the current filters.<br/>",
        "<b>Map:</b> one circle per record, placed at its site. Color shows Observed &minus; ",
        "Predicted (capped at &plusmn;", COLOR_LIMIT, " days) and size shows how far apart the ",
        "two dates are, regardless of direction. ",
        "<b>Histogram (lower left):</b> how many records fall in each 2-day bin of Observed &minus; ",
        "Predicted; the dotted line marks 0 (observed on the predicted date). ",
        "<b>Scatterplot (lower right):</b> one point per record, with the predicted day of year ",
        "on the horizontal axis and the first observed day of year on the vertical axis, colored as on ",
        "the map. Points on the dashed 1:1 line were observed on the predicted date; points above it ",
        "were observed later than predicted and points below it earlier."))
    )
  )
)

# ---- Server -----------------------------------------------------------------

server <- function(input, output, session) {

  filtered <- reactive({
    d <- dat
    if (!identical(input$year, "all")) d <- d[d$year == as.integer(input$year), ]
    d <- d[d$common_name %in% input$species & d$Phenophase %in% input$phase, ]

    pn <- d$numdays_since_prior_no
    in_range <- !is.na(pn) & pn >= input$prior_no[1] & pn <= input$prior_no[2]
    d <- d[in_range | (is.na(pn) & isTRUE(input$keep_na_prior)), ]

    d[d$abs_diff <= input$outlier, ]
  })

  # Words used in titles
  title_bits <- reactive({
    list(
      phase   = if (length(input$phase)) join_words(input$phase) else "(no phenophase)",
      noun    = if (length(input$phase)) join_words(unname(noun_for(input$phase))) else "(no phenophase)",
      species = if (length(input$species)) join_words(input$species) else "(no species)",
      year    = if (identical(input$year, "all")) "all years" else input$year
    )
  })

  output$map_title <- renderUI({
    b <- title_bits()
    HTML(sprintf(
      "PRISM-predicted <b>%s</b> dates vs. dates <b>%s</b> were first observed for <b>%s</b> in <b>%s</b>",
      b$phase, b$noun, b$species, b$year))
  })

  output$hist_title <- renderUI({
    HTML("Days between first observation and PRISM prediction (observed &minus; predicted)")
  })

  output$scatter_title <- renderUI({
    HTML("First observed vs. PRISM-predicted dates (day of year)")
  })

  # ---- Statistics ----
  output$stats <- renderUI({
    d <- filtered()$diff
    n <- length(d)
    f <- function(x) if (n == 0) "–" else formatC(x, format = "f", digits = 3)
    tagList(
      stat_block("Mean Absolute Error", f(mean(abs(d))), STAT_INFO$mae),
      stat_block("Root Mean Squared Error", f(sqrt(mean(d^2))), STAT_INFO$rmse),
      stat_block("Bias", f(mean(d)), STAT_INFO$bias),
      stat_block("Number of observations", format(n, big.mark = ","), STAT_INFO$nobs),
      stat_block("Number of sites", format(length(unique(filtered()$site_id)), big.mark = ","),
                 STAT_INFO$nsit)
    )
  })

  # ---- Map ----
  output$map <- renderLeaflet({
    leaflet(options = leafletOptions(zoomSnap = 0.25, minZoom = 2)) %>%
      addProviderTiles(providers$Esri.WorldGrayCanvas) %>%
      setView(lng = -98, lat = 41, zoom = 3.5) %>%
      addControl(HTML(size_legend_html()), position = "bottomleft") %>%
      addLegend("bottomright", pal = diff_pal,
                values = c(-COLOR_LIMIT, COLOR_LIMIT),
                title = HTML("Obs &minus; Pred (days)"),
                labFormat = legend_labels,
                opacity = 1)
  })

  observe({
    d <- filtered()
    d <- d[order(-d$abs_diff), ]   # draw big circles first, small ones on top
    proxy <- leafletProxy("map") %>% clearMarkers() %>% removeControl("nodata")
    if (nrow(d) == 0) {
      proxy %>% addControl(div(class = "nodata", "No observations match the current filters."),
                           position = "topright", layerId = "nodata")
      return()
    }
    proxy %>%
      addCircleMarkers(
        lng = d$longitude, lat = d$latitude,
        radius = radius_for(d$diff),
        fillColor = diff_pal(clamp(d$diff)), fillOpacity = 0.85,
        color = "#666666", weight = 0.6, opacity = 0.9,
        label = lapply(d$hover, HTML),
        labelOptions = labelOptions(textsize = "12px", direction = "auto")
      )
  })

  # ---- Histogram ----
  output$hist <- renderPlotly({
    d <- filtered()
    validate(need(nrow(d) > 0, "No observations match the current filters."))
    plot_ly(d, x = ~diff, type = "histogram",
            xbins = list(size = 2),
            marker = list(color = TAB_GREEN, line = list(color = "#ffffff", width = 0.5)),
            hovertemplate = "%{x} days: %{y} observations<extra></extra>") %>%
      layout(
        bargap = 0.05,
        xaxis = list(title = list(text = "First observed − PRISM-predicted (days)",
                                  font = list(size = 11)),
                     zeroline = FALSE, showgrid = FALSE, tickfont = list(size = 10)),
        yaxis = list(title = list(text = "Number of observations", font = list(size = 11)),
                     gridcolor = "#eeeeee", tickfont = list(size = 10)),
        shapes = list(list(type = "line", x0 = 0, x1 = 0, yref = "paper", y0 = 0, y1 = 1,
                           line = list(color = "#999999", width = 1, dash = "dot"))),
        margin = list(l = 55, r = 10, t = 5, b = 45),
        font = list(family = "Arial", color = TAB_TEXT)
      ) %>%
      config(displayModeBar = FALSE)
  })

  # ---- Scatterplot ----
  output$scatter <- renderPlotly({
    d <- filtered()
    validate(need(nrow(d) > 0, "No observations match the current filters."))
    rng <- range(c(d$pred_doy, d$obs_doy)) + c(-5, 5)
    plot_ly(d, x = ~pred_doy, y = ~obs_doy, type = "scatter", mode = "markers",
            text = ~hover, hoverinfo = "text",
            marker = list(color = diff_pal(clamp(d$diff)), size = 8, opacity = 0.85,
                          line = list(color = "#666666", width = 0.6))) %>%
      layout(
        xaxis = list(title = list(text = "PRISM-predicted date (day of year)", font = list(size = 11)),
                     range = rng, gridcolor = "#eeeeee", zeroline = FALSE, tickfont = list(size = 10)),
        yaxis = list(title = list(text = "First observed date (day of year)", font = list(size = 11)),
                     range = rng, gridcolor = "#eeeeee", zeroline = FALSE, tickfont = list(size = 10)),
        shapes = list(list(type = "line", x0 = rng[1], y0 = rng[1], x1 = rng[2], y1 = rng[2],
                           line = list(color = "#999999", width = 1, dash = "dash"))),
        annotations = list(list(x = rng[2], y = rng[2], text = "1:1 line", showarrow = FALSE,
                                xanchor = "right", yanchor = "top", yshift = -4,
                                font = list(size = 10, color = "#999999"))),
        hoverlabel = list(bgcolor = "#ffffff", font = list(size = 11, color = TAB_TEXT),
                          align = "left"),
        margin = list(l = 55, r = 10, t = 5, b = 45),
        font = list(family = "Arial", color = TAB_TEXT)
      ) %>%
      config(displayModeBar = FALSE)
  })
}

shinyApp(ui, server)
