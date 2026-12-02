pubmedCloudPlan <- function(question, previous, model, provider, progress) {
  label <- c(openai = "OpenAI", deepseek = "DeepSeek")[[provider]]
  variable <- c(openai = "OPENAI_API_KEY", deepseek = "DEEPSEEK_API_KEY")[[provider]]
  key <- trimws(Sys.getenv(variable))
  if (!nzchar(key)) {
    message("Set ", variable, " in your user .Renviron to use ", label,
            ". Restart R and rerun your getPubmed() call.")
    return(NULL)
  }

  if (progress) message("Interpreting the literature question with the ", label, " API.")
  prompt <- pubmedQuestionPrompt(question, previous)
  payload <- list(model = model, messages = prompt$messages, stream = FALSE)
  if (provider == "openai") {
    payload$response_format <- list(type = "json_schema", json_schema = list(
      name = "pubmed_search", strict = TRUE, schema = prompt$schema
    ))
  } else {
    payload$response_format <- list(type = "json_object")
    payload$max_tokens <- 1024L
  }
  response <- pubmedCloudRequest(provider, key, payload)
  if (response$status_code != 200L) {
    stop(label, " returned HTTP ", response$status_code,
         ". Check your API key, model access and account limits.", call. = FALSE)
  }
  body <- jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
  choices <- body$choices
  content <- if (length(choices)) choices[[1L]]$message$content
  pubmedDecodePlan(content)
}

pubmedCloudRequest <- function(provider, key, payload) {
  endpoints <- c(openai = "https://api.openai.com/v1/chat/completions",
                 deepseek = "https://api.deepseek.com/chat/completions")
  handle <- curl::new_handle(connecttimeout = 5, timeout = 75, followlocation = FALSE,
                             postfields = jsonlite::toJSON(payload, auto_unbox = TRUE))
  curl::handle_setheaders(handle, "Content-Type" = "application/json",
                          Authorization = paste("Bearer", key))
  curl::curl_fetch_memory(endpoints[[provider]], handle = handle)
}
