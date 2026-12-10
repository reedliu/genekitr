# Answers, follow-up suggestions and change summaries for genAsk().
#
# Every sentence is filled from the result tables by fixed rules; no language
# model writes or rewords it. Each number in an answer is recorded in
# x$answer$facts with an R expression that recomputes it from the result.

# --- language ------------------------------------------------------------------

askLang <- function(text, default = "zh") {
  forced <- getOption("genekitr.ask_lang", "auto")
  if (forced %in% c("zh", "en")) return(forced)
  if (grepl("[\u4e00-\u9fff]", text)) return("zh")
  words <- regmatches(text, gregexpr("\\b[a-z]{2,}\\b", text))[[1]]
  if (length(words) >= 2L) return("en")
  default
}

askCatalog <- list(
  genes_q = c(en = "Which genes should I use? Write the gene symbols.", zh = "\u8981\u5206\u6790\u54ea\u4e9b\u57fa\u56e0\uff1f\u8bf7\u5199\u51fa\u57fa\u56e0\u7b26\u53f7\u3002"),
  stage_unread = c(en = "I could not read the age condition '%s' for the %s atlas. Which ages?",
                   zh = "\u65e0\u6cd5\u8bc6\u522b\u65f6\u671f\u6761\u4ef6\u300c%s\u300d\uff08%s\uff09\u3002\u8981\u770b\u54ea\u4e9b\u65f6\u671f\uff1f"),
  stage_none = c(en = "No %s ages match '%s' (available: %s to %s). Which ages?",
                 zh = "%s \u4e2d\u6ca1\u6709\u7b26\u5408\u300c%s\u300d\u7684\u65f6\u671f\uff08\u73b0\u6709 %s \u81f3 %s\uff09\u3002\u8981\u770b\u54ea\u4e9b\u65f6\u671f\uff1f"),
  all_ages = c(en = "All ages", zh = "\u5168\u90e8\u65f6\u671f"),
  n_ages = c(en = "%d ages", zh = "%d \u4e2a\u65f6\u671f"),
  cond_q = c(en = "'%s' cannot be applied yet. %s Continue without it?",
             zh = "\u300c%s\u300d\u76ee\u524d\u65e0\u6cd5\u4f5c\u4e3a\u7b5b\u9009\u6761\u4ef6\u3002%s\u8981\u4e0d\u52a0\u8fd9\u4e2a\u6761\u4ef6\u7ee7\u7eed\u5417\uff1f"),
  cond_continue = c(en = "Continue without this condition", zh = "\u4e0d\u52a0\u8fd9\u4e2a\u6761\u4ef6\u7ee7\u7eed"),
  cond_continue_site = c(en = "Use all metastatic samples", zh = "\u7528\u5168\u90e8\u8f6c\u79fb\u7076\u7ee7\u7eed"),
  cond_continue_d = c(en = "recorded in the plan as not applied; the answer states the population covered",
                      zh = "\u8ba1\u5212\u4e2d\u8bb0\u4e3a\u672a\u5e94\u7528\uff0c\u56de\u7b54\u4f1a\u5199\u660e\u5b9e\u9645\u8986\u76d6\u7684\u6837\u672c"),
  cond_stop = c(en = "Stop here", zh = "\u505c\u6b62"),
  cond_stop_d = c(en = "no plan is made", zh = "\u4e0d\u751f\u6210\u8ba1\u5212"),
  reason_site = c(en = "TCGA samples are labeled primary or metastatic, without the metastatic site.",
                  zh = "TCGA \u6837\u672c\u53ea\u6807\u6ce8\u539f\u53d1\u7076\u6216\u8f6c\u79fb\u7076\uff0c\u6ca1\u6709\u8f6c\u79fb\u90e8\u4f4d\u3002"),
  reason_mut = c(en = "Filtering samples by mutation status is not yet connected to this analysis.",
                 zh = "\u6309\u7a81\u53d8\u72b6\u6001\u7b5b\u9009\u6837\u672c\u5c1a\u672a\u63a5\u5165\u8fd9\u9879\u5206\u6790\u3002"),
  reason_clin = c(en = "TCGA clinical fields (sex, age, tumor stage, treatment) are not yet available as filters.",
                  zh = "TCGA \u4e34\u5e8a\u4fe1\u606f\uff08\u6027\u522b\u3001\u5e74\u9f84\u3001\u80bf\u7624\u5206\u671f\u3001\u6cbb\u7597\u7b49\uff09\u5c1a\u672a\u63a5\u5165\u7b5b\u9009\u3002"),
  reason_mouse_region = c(en = "The mouse atlas plan has no region filter yet; it summarizes all region records.",
                          zh = "Allen \u5c0f\u9f20\u53d1\u80b2\u56fe\u8c31\u7684\u8ba1\u5212\u5c1a\u65e0\u8111\u533a\u7b5b\u9009\uff0c\u53ea\u6c47\u603b\u5168\u90e8\u533a\u57df\u8bb0\u5f55\u3002"),
  reason_dev = c(en = "Brain development data come from normal donors; plans filter by region and age only.",
                 zh = "\u8111\u53d1\u80b2\u6570\u636e\u6765\u81ea\u6b63\u5e38\u4f9b\u4f53\uff0c\u53ea\u80fd\u6309\u8111\u533a\u548c\u65f6\u671f\u7b5b\u9009\u3002"),
  reason_meth = c(en = "Methylation-RNA plans filter by cohort, probe and sample type only.",
                  zh = "\u7532\u57fa\u5316\u4e0e RNA \u76f8\u5173\u53ea\u80fd\u6309\u961f\u5217\u3001\u63a2\u9488\u548c\u6837\u672c\u7c7b\u578b\u7b5b\u9009\u3002"),
  reason_celltype = c(en = "BrainSpan and the Allen atlas give region-level (tissue) expression only and cannot separate cell types; a region-level result does not show which cells express the gene.",
                      zh = "BrainSpan \u548c Allen \u56fe\u8c31\u53ea\u63d0\u4f9b\u8111\u533a\u7ea7\uff08\u7ec4\u7ec7\u5757\uff09\u8868\u8fbe\uff0c\u4e0d\u80fd\u533a\u5206\u7ec6\u80de\u7c7b\u578b\uff1b\u8111\u533a\u7ea7\u7ed3\u679c\u4e0d\u80fd\u8bf4\u660e\u662f\u54ea\u7c7b\u7ec6\u80de\u8868\u8fbe\u3002"),
  cond_continue_cell = c(en = "Look at region-level expression instead (no cell-type filter)", zh = "\u6539\u67e5\u8111\u533a\u7ea7\u8868\u8fbe\uff08\u4e0d\u533a\u5206\u7ec6\u80de\u7c7b\u578b\uff09"),
  genes_all_dropped = c(en = "That would remove every gene; the plan was not changed.", zh = "\u8fd9\u6837\u4f1a\u53bb\u6389\u5168\u90e8\u57fa\u56e0\uff0c\u8ba1\u5212\u672a\u6539\u52a8\u3002"),
  cond_unclear = c(en = "It is not clear whether to continue or stop; nothing was run. Reply 1 to continue without the condition or 2 to stop.",
                   zh = "\u6ca1\u80fd\u786e\u5b9a\u662f\u7ee7\u7eed\u8fd8\u662f\u505c\u6b62\uff0c\u5c1a\u672a\u6267\u884c\u3002\u8bf7\u56de\u590d 1 \u7ee7\u7eed\uff08\u4e0d\u52a0\u8fd9\u4e2a\u6761\u4ef6\uff09\u6216 2 \u505c\u6b62\u3002"),
  note_probe_only = c(en = "Switched to the only other probe with paired samples in this scope: %s (%s).",
                      zh = "\u5df2\u6362\u7528\u8be5\u6837\u672c\u8303\u56f4\u5185\u552f\u4e00\u6709\u914d\u5bf9\u6837\u672c\u7684\u66ff\u4ee3\u63a2\u9488 %s\uff08%s\uff09\u3002"),
  reason_other = c(en = "This plan has no filter for it.", zh = "\u8fd9\u9879\u5206\u6790\u6ca1\u6709\u5bf9\u5e94\u7684\u7b5b\u9009\u3002"),
  tissue_broader = c(en = "Early samples are only labeled '%s', which includes %s. Include them, shown as a separate label?",
                     zh = "\u65e9\u671f\u6837\u672c\u53ea\u6807\u4e3a\u300c%s\u300d\uff0c\u5b83\u5305\u542b%s\u3002\u8981\u4e00\u8d77\u7eb3\u5165\u5e76\u5206\u5f00\u663e\u793a\u5417\uff1f"),
  only = c(en = "Only %s", zh = "\u53ea\u770b%s"),
  tissue_multi = c(en = "'%s' matches %d BrainSpan regions. Which one?",
                   zh = "\u300c%s\u300d\u5bf9\u5e94 BrainSpan \u7684 %d \u4e2a\u8111\u533a\uff0c\u9009\u54ea\u4e00\u4e2a\uff1f"),
  all_these = c(en = "All of these, shown separately", zh = "\u4ee5\u4e0a\u5168\u90e8\uff0c\u5206\u5f00\u663e\u793a"),
  tissue_absent_at = c(en = "'%s' (%s) has no BrainSpan samples at the selected ages. Which region?",
                       zh = "\u300c%s\u300d\uff08%s\uff09\u5728\u6240\u9009\u65f6\u671f\u6ca1\u6709 BrainSpan \u6837\u672c\u3002\u8981\u770b\u54ea\u4e2a\u8111\u533a\uff1f"),
  tissue_none = c(en = "No BrainSpan region matches '%s'. Which region?",
                  zh = "BrainSpan \u6ca1\u6709\u4e0e\u300c%s\u300d\u5bf9\u5e94\u7684\u8111\u533a\u3002\u8981\u770b\u54ea\u4e2a\u8111\u533a\uff1f"),
  no_samples_at = c(en = "no samples at the selected ages", zh = "\u6240\u9009\u65f6\u671f\u65e0\u6837\u672c"),
  coverage = c(en = "%s to %s, %d stages, max donors %d", zh = "%s \u81f3 %s\uff0c%d \u4e2a\u65f6\u671f\uff0c\u6700\u591a %d \u540d\u4f9b\u4f53"),
  genes_one = c(en = "Methylation and RNA are compared for one gene at a time. Which gene?",
                zh = "\u7532\u57fa\u5316\u4e0e RNA \u76f8\u5173\u4e00\u6b21\u53ea\u5206\u6790\u4e00\u4e2a\u57fa\u56e0\uff0c\u9009\u54ea\u4e00\u4e2a\uff1f"),
  cohort_multi = c(en = "'%s' matches %d TCGA cohorts. Which one?", zh = "\u300c%s\u300d\u5bf9\u5e94 %d \u4e2a TCGA \u961f\u5217\uff0c\u9009\u54ea\u4e00\u4e2a\uff1f"),
  cohort_any = c(en = "Which TCGA cohort?", zh = "\u7528\u54ea\u4e2a TCGA \u961f\u5217\uff1f"),
  sample_unmatched = c(en = "I could not match '%s' to a TCGA sample type. Which samples?",
                       zh = "\u65e0\u6cd5\u628a\u300c%s\u300d\u5bf9\u5e94\u5230 TCGA \u6837\u672c\u7c7b\u578b\u3002\u8981\u7528\u54ea\u4e9b\u6837\u672c\uff1f"),
  sample_multi = c(en = "The request names %s. Which samples should the correlation use?",
                   zh = "\u8bf7\u6c42\u91cc\u540c\u65f6\u5199\u4e86%s\u3002\u76f8\u5173\u5206\u6790\u7528\u54ea\u7c7b\u6837\u672c\uff1f"),
  sample_absent = c(en = "%1$s has no %2$s samples with %3$s data. Which samples?",
                    zh = "%1$s \u4e2d\u6ca1\u6709\u5e26 %3$s \u6570\u636e\u7684%2$s\u6837\u672c\u3002\u8981\u7528\u54ea\u4e9b\u6837\u672c\uff1f"),
  sample_none_left = c(en = "Excluding %s leaves no samples. Which samples?", zh = "\u6392\u9664%s\u540e\u6ca1\u6709\u5269\u4f59\u6837\u672c\u3002\u8981\u7528\u54ea\u4e9b\u6837\u672c\uff1f"),
  all_types = c(en = "All sample types, analyzed separately", zh = "\u5168\u90e8\u6837\u672c\u7c7b\u578b\uff0c\u5206\u522b\u5206\u6790"),
  paired_n = c(en = "%s paired samples", zh = "%s \u5bf9\u914d\u5bf9\u6837\u672c"),
  not_checked = c(en = "not checked in local planning", zh = "\u672c\u673a\u89c4\u5212\u672a\u6838\u5bf9"),
  probe_local = c(en = "Local planning cannot list %s probes. Reply with a probe ID such as cg02823866, or allow one probe-list query.",
                  zh = "\u672c\u673a\u89c4\u5212\u65e0\u6cd5\u5217\u51fa %s \u7684\u63a2\u9488\u3002\u8bf7\u56de\u590d\u63a2\u9488 ID\uff08\u4f8b\u5982 cg02823866\uff09\uff0c\u6216\u5141\u8bb8\u67e5\u8be2\u4e00\u6b21\u63a2\u9488\u5217\u8868\u3002"),
  probe_query = c(en = "Query the probe list (sends %s and %s to cBioPortal)",
                  zh = "\u67e5\u8be2\u63a2\u9488\u5217\u8868\uff08\u4f1a\u628a %s \u548c %s \u53d1\u9001\u5230 cBioPortal\uff09"),
  probe_list = c(en = "%1$s has %2$d HM450 probes in %3$s, listed by position. Which probe?",
                 zh = "%1$s \u5728 %3$s \u4e2d\u6709 %2$d \u4e2a HM450 \u63a2\u9488\uff0c\u6309\u4f4d\u7f6e\u6392\u5217\u3002\u9009\u54ea\u4e00\u4e2a\uff1f"),
  probe_instead = c(en = "Which probe instead?", zh = "\u6362\u6210\u54ea\u4e2a\u63a2\u9488\uff1f"),
  precheck = c(en = "Checking the probe list: sending %s and %s to cBioPortal. Use genAsk(..., local = TRUE) to plan without it.",
               zh = "\u6b63\u5728\u6838\u5bf9\u63a2\u9488\u5217\u8868\uff1a\u4f1a\u628a %s \u548c %s \u53d1\u9001\u5230 cBioPortal\u3002\u5982\u9700\u5b8c\u5168\u5728\u672c\u673a\u89c4\u5212\uff0c\u53ef\u7528 genAsk(..., local = TRUE)\u3002"),
  note_ignored_gene = c(en = "Ignored gene %s: not written in the request.", zh = "\u5df2\u5ffd\u7565\u57fa\u56e0 %s\uff1a\u8bf7\u6c42\u4e2d\u6ca1\u6709\u5199\u3002"),
  note_ignored_field = c(en = "Ignored %s '%s': not written in the request.", zh = "\u5df2\u5ffd\u7565 %s\u300c%s\u300d\uff1a\u8bf7\u6c42\u4e2d\u6ca1\u6709\u5199\u3002"),
  note_condition_gene = c(en = "%s describes a condition, not a gene to query.", zh = "%s \u662f\u6761\u4ef6\u7684\u4e00\u90e8\u5206\uff0c\u4e0d\u4f5c\u4e3a\u67e5\u8be2\u57fa\u56e0\u3002"),
  note_read_gene = c(en = "Read gene %s from the request; the model returned none.",
                     zh = "\u6a21\u578b\u672a\u7ed9\u51fa\u57fa\u56e0\uff0c\u5df2\u4ece\u8bf7\u6c42\u4e2d\u8bfb\u53d6 %s\u3002"),
  note_context = c(en = "Recorded '%s'. The choice card does not filter by it; choose an option, then refine.",
                   zh = "\u5df2\u8bb0\u5f55\u300c%s\u300d\u3002\u7814\u7a76\u95ee\u9898\u5217\u8868\u4e0d\u6309\u5b83\u7b5b\u9009\uff1b\u9009\u5b9a\u95ee\u9898\u540e\u53ef\u4ee5\u518d\u9650\u5b9a\u3002"),
  note_not_applied = c(en = "Not applied: '%s'.", zh = "\u672a\u5e94\u7528\uff1a\u300c%s\u300d\u3002"),
  note_probe_allowed = c(en = "The probe list was queried with your permission.", zh = "\u5df2\u6309\u4f60\u7684\u540c\u610f\u67e5\u8be2\u63a2\u9488\u5217\u8868\u3002"),
  note_not_probe = c(en = "%s is not an HM450 probe for %s in %s.", zh = "%s \u4e0d\u662f %s \u5728 %s \u4e2d\u7684 HM450 \u63a2\u9488\u3002"),
  note_probe_unchecked = c(en = "Probe %s and the sample types were not prechecked (local planning); runPlan() stops if the probe is not measured.",
                           zh = "\u672c\u673a\u89c4\u5212\u672a\u6838\u5bf9\u63a2\u9488 %s \u548c\u6837\u672c\u7c7b\u578b\uff1b\u6267\u884c\u65f6\u82e5\u8be5\u63a2\u9488\u65e0\u6570\u636e\u4f1a\u505c\u6b62\u3002"),
  note_absent_exclude = c(en = "%s has no %s samples; nothing to exclude.", zh = "%s \u4e2d\u6ca1\u6709%s\u6837\u672c\uff0c\u65e0\u9700\u6392\u9664\u3002"),
  unsupported = c(en = "This request is outside what genAsk() can plan. Supported: next steps for a gene list, brain development expression, and methylation-RNA correlation in TCGA cohorts.",
                  zh = "\u8fd9\u4e2a\u8bf7\u6c42\u8d85\u51fa\u4e86 genAsk() \u76ee\u524d\u80fd\u505a\u7684\u8303\u56f4\u3002\u76ee\u524d\u652f\u6301\uff1a\u57fa\u56e0\u540d\u5355\u7684\u4e0b\u4e00\u6b65\u3001\u8111\u53d1\u80b2\u8868\u8fbe\uff0c\u4ee5\u53ca TCGA \u961f\u5217\u4e2d\u7684\u7532\u57fa\u5316\u4e0e RNA \u76f8\u5173\u3002"),
  stopped = c(en = "Stopped; no plan was made.", zh = "\u5df2\u505c\u6b62\uff0c\u672a\u751f\u6210\u8ba1\u5212\u3002"),
  reply_pick = c(en = "Reply with a number or the option text, e.g. genAsk(\"1\").",
                 zh = "\u76f4\u63a5\u56de\u590d\u7f16\u53f7\u6216\u9009\u9879\u6587\u5b57\uff0c\u4f8b\u5982 genAsk(\"1\")\u3002"),
  reply_pick_prev = c(en = "Reply with genAsk(\"<number>\", previous = <this object>).",
                      zh = "\u56de\u590d genAsk(\"<\u7f16\u53f7>\", previous = <\u8fd9\u4e2a\u5bf9\u8c61>)\u3002"),
  reply_free = c(en = "Reply with genAsk(\"<your answer>\").", zh = "\u76f4\u63a5\u56de\u590d\uff0c\u4f8b\u5982 genAsk(\"TCF7L2\")\u3002"),
  reply_free_prev = c(en = "Reply with genAsk(\"<your answer>\", previous = <this object>).",
                      zh = "\u56de\u590d genAsk(\"<\u56de\u7b54>\", previous = <\u8fd9\u4e2a\u5bf9\u8c61>)\u3002"),
  more_options = c(en = "... %d more in <this object>$options; you can also reply with the value.",
                   zh = "\u2026\u2026\u53e6\u6709 %d \u9879\uff0c\u89c1 <\u8fd9\u4e2a\u5bf9\u8c61>$options\uff1b\u4e5f\u53ef\u4ee5\u76f4\u63a5\u56de\u590d\u9009\u9879\u5185\u5bb9\u3002"),
  note = c(en = "Note: ", zh = "\u6ce8\uff1a"),
  option_negated = c(en = "Left out %s. Name the one to use (%s), or reply with its number.", zh = "\u5df2\u6392\u9664 %s\u3002\u8bf7\u5199\u660e\u8981\u7528\u54ea\u4e00\u4e2a\uff08%s\uff09\uff0c\u6216\u56de\u590d\u7f16\u53f7\u3002"),
  sample_add_absent = c(en = "%1$s has no %2$s samples with %3$s data (paired samples: %4$s). Continue with the current samples, or choose another scope?",
                        zh = "%1$s \u5f53\u524d\u961f\u5217\u6ca1\u6709%2$s\u6837\u672c\u7684 %3$s \u6570\u636e\uff08\u6709\u914d\u5bf9\u7684\u6837\u672c\uff1a%4$s\uff09\u3002\u662f\u5426\u6309\u73b0\u6709\u6837\u672c\u8303\u56f4\u7ee7\u7eed\uff1f"),
  keep_scope = c(en = "Continue with the current samples (%s)", zh = "\u6309\u73b0\u6709\u6837\u672c\u8303\u56f4\u7ee7\u7eed\uff08%s\uff09"),
  pick_number = c(en = "Choose a number from 1 to %d.", zh = "\u8bf7\u9009\u62e9 1 \u5230 %d \u4e4b\u95f4\u7684\u7f16\u53f7\u3002"),
  pick_text = c(en = "Reply with one of the option numbers.", zh = "\u8bf7\u56de\u590d\u9009\u9879\u7f16\u53f7\u3002"),
  not_listed_probe = c(en = "%s is not one of the listed probes.", zh = "%s \u4e0d\u5728\u5217\u51fa\u7684\u63a2\u9488\u4e2d\u3002"),
  adjacent_successor = c(en = "BrainSpan has '%1$s' samples only up to %3$s; later thalamic samples are labelled '%2$s'. The two labels cover different anatomical extents, and the coverage table does not show that they come from the same site. The adjacent ages use '%1$s' only by default. Also show '%2$s' alongside, as a separate label with its own donor counts?",
                         zh = "BrainSpan \u4e2d\u300c%1$s\u300d\u53ea\u6709\u5230 %3$s \u7684\u6837\u672c\uff0c\u4e4b\u540e\u7684\u4e18\u8111\u6837\u672c\u6807\u6ce8\u4e3a\u300c%2$s\u300d\u3002\u4e24\u4e2a\u6807\u7b7e\u7684\u89e3\u5256\u8303\u56f4\u4e0d\u540c\uff0c\u8986\u76d6\u8868\u4e0d\u80fd\u8bf4\u660e\u4e8c\u8005\u53d6\u81ea\u540c\u4e00\u90e8\u4f4d\u3002\u76f8\u90bb\u65f6\u671f\u9ed8\u8ba4\u53ea\u67e5%1$s\u3002\u8981\u5e76\u5217\u67e5\u770b%2$s\u5417\uff08\u4e24\u4e2a\u6807\u7b7e\u5206\u5f00\u5448\u73b0\uff0c\u5404\u81ea\u7ed9\u51fa\u4f9b\u4f53\u6570\uff09\uff1f"),
  stage_all_excluded = c(en = "Excluding %s leaves no ages in the current selection; the plan was not changed.",
                         zh = "\u6392\u9664 %s \u540e\u5f53\u524d\u9009\u62e9\u4e2d\u6ca1\u6709\u5269\u4f59\u65f6\u671f\uff0c\u8ba1\u5212\u672a\u6539\u52a8\u3002"),
  tissue_successor = c(en = "In BrainSpan, '%1$s' is labelled only at early ages; later thalamic samples are labelled '%2$s', which covers a different extent and is not shown to be the same site. Include it, shown separately?",
                       zh = "BrainSpan \u4e2d\u300c%1$s\u300d\u53ea\u7528\u4e8e\u65e9\u671f\u6837\u672c\uff0c\u4e4b\u540e\u7684\u4e18\u8111\u6837\u672c\u6807\u6ce8\u4e3a\u300c%2$s\u300d\uff0c\u4e24\u8005\u89e3\u5256\u8303\u56f4\u4e0d\u540c\uff0c\u4e0d\u80fd\u89c6\u4e3a\u540c\u4e00\u90e8\u4f4d\u3002\u8981\u4e00\u8d77\u770b\uff08\u5206\u5f00\u663e\u793a\uff09\u5417\uff1f"),
  precheck_failed = c(en = "Checking %1$s in TCGA %2$s on cBioPortal failed: %3$s Methylation and RNA cannot be paired for this cohort yet. Ask again with another cohort, e.g. genAsk(\"%1$s methylation and RNA in LUAD\").",
                      zh = "\u5728 cBioPortal \u6838\u5bf9 TCGA %2$s \u7684 %1$s \u65f6\u5931\u8d25\uff1a%3$s \u8be5\u961f\u5217\u6682\u65f6\u65e0\u6cd5\u914d\u5bf9\u7532\u57fa\u5316\u4e0e RNA\u3002\u53ef\u4ee5\u6362\u4e00\u4e2a\u961f\u5217\u91cd\u65b0\u63d0\u95ee\uff0c\u4f8b\u5982 genAsk(\"LUAD \u4e2d %1$s \u7532\u57fa\u5316\u548c RNA \u7684\u76f8\u5173\")\u3002"),
  probe_none = c(en = "The TCGA %2$s HM450 methylation profile on cBioPortal has no probe annotated to %1$s (the PanCancer profile keeps only some probes per gene), so methylation and RNA cannot be paired here. Ask again with another cohort, e.g. genAsk(\"%1$s methylation and RNA in LUAD\"), or another gene.",
                 zh = "cBioPortal \u4e0a TCGA %2$s \u7684 HM450 \u7532\u57fa\u5316\u6570\u636e\u6ca1\u6709\u6ce8\u91ca\u5230 %1$s \u7684\u63a2\u9488\uff08PanCancer \u6570\u636e\u5bf9\u6bcf\u4e2a\u57fa\u56e0\u53ea\u4fdd\u7559\u90e8\u5206\u63a2\u9488\uff09\uff0c\u56e0\u6b64\u65e0\u6cd5\u914d\u5bf9\u7532\u57fa\u5316\u4e0e RNA\u3002\u53ef\u4ee5\u6362\u4e00\u4e2a\u961f\u5217\u91cd\u65b0\u63d0\u95ee\uff0c\u4f8b\u5982 genAsk(\"LUAD \u4e2d %1$s \u7532\u57fa\u5316\u548c RNA \u7684\u76f8\u5173\")\uff0c\u6216\u6362\u4e00\u4e2a\u57fa\u56e0\u3002"),
  probe_no_other = c(en = "%1$s has no other HM450 probe in TCGA %2$s; the current probe is the only one.",
                     zh = "%1$s \u5728 TCGA %2$s \u4e2d\u6ca1\u6709\u5176\u4ed6 HM450 \u63a2\u9488\uff0c\u5f53\u524d\u63a2\u9488\u662f\u552f\u4e00\u7684\u4e00\u4e2a\u3002"),
  no_change = c(en = "Nothing in this request changes the current analysis, so it is kept as it is. Reply with a number below, or name what to change (for example probe, sample type, age or region).",
                zh = "\u8fd9\u53e5\u8bdd\u6ca1\u6709\u8bfb\u51fa\u8981\u6539\u7684\u6761\u4ef6\uff0c\u5f53\u524d\u5206\u6790\u4fdd\u6301\u4e0d\u53d8\u3002\u53ef\u4ee5\u56de\u590d\u4e0b\u9762\u7684\u7f16\u53f7\uff0c\u6216\u5199\u660e\u8981\u6539\u54ea\u4e00\u9879\uff08\u4f8b\u5982\u63a2\u9488\u3001\u6837\u672c\u7c7b\u578b\u3001\u65f6\u671f\u6216\u8111\u533a\uff09\u3002"),
  planned_only = c(en = "Plan only (not run). Reply \"run\" to run it; running queries %s.",
                   zh = "\u4ec5\u751f\u6210\u8ba1\u5212\uff0c\u5c1a\u672a\u6267\u884c\u3002\u56de\u590d\u300c\u8fd0\u884c\u300d\u5373\u53ef\u6267\u884c\uff1b\u6267\u884c\u65f6\u4f1a\u67e5\u8be2 %s\u3002"),
  model_missing = c(en = "The local model is not ready. Run setModel(), or edit an example plan: readPlan(system.file(\"extdata\", \"plans\", \"tcf7l2-visual.json\", package = \"genekitr\")).",
                    zh = "\u672c\u673a\u6a21\u578b\u5c1a\u672a\u5c31\u7eea\u3002\u8bf7\u5148\u8fd0\u884c setModel()\uff0c\u6216\u7f16\u8f91\u793a\u4f8b\u8ba1\u5212\uff1areadPlan(system.file(\"extdata\", \"plans\", \"tcf7l2-visual.json\", package = \"genekitr\"))\u3002"))

askT <- function(key, lang = "en", ...) {
  entry <- askCatalog[[key]]
  if (is.null(entry)) stop("Unknown text key '", key, "'.", call. = FALSE)
  template <- entry[[if (identical(lang, "zh")) "zh" else "en"]]
  if (...length()) sprintf(template, ...) else template
}

askRegionZh <- c(
  "amygdaloid complex" = "\u674f\u4ec1\u6838\u590d\u5408\u4f53",
  "anterior (rostral) cingulate (medial prefrontal) cortex" = "\u524d\u6263\u5e26\u56de\uff08\u5185\u4fa7\u524d\u989d\u53f6\uff09\u76ae\u5c42",
  "caudal ganglionic eminence" = "\u5c3e\u4fa7\u795e\u7ecf\u8282\u9686\u8d77",
  "cerebellar cortex" = "\u5c0f\u8111\u76ae\u5c42",
  "cerebellum" = "\u5c0f\u8111",
  "dorsal thalamus" = "\u80cc\u4fa7\u4e18\u8111",
  "dorsolateral prefrontal cortex" = "\u80cc\u5916\u4fa7\u524d\u989d\u53f6\u76ae\u5c42",
  "hippocampus (hippocampal formation)" = "\u6d77\u9a6c\uff08\u6d77\u9a6c\u7ed3\u6784\uff09",
  "inferolateral temporal cortex (area TEv, area 20)" = "\u989e\u4e0b\u5916\u4fa7\u76ae\u5c42\uff08TEv/20 \u533a\uff09",
  "lateral ganglionic eminence" = "\u5916\u4fa7\u795e\u7ecf\u8282\u9686\u8d77",
  "medial ganglionic eminence" = "\u5185\u4fa7\u795e\u7ecf\u8282\u9686\u8d77",
  "mediodorsal nucleus of thalamus" = "\u4e18\u8111\u80cc\u5185\u4fa7\u6838",
  "occipital neocortex" = "\u6795\u53f6\u65b0\u76ae\u5c42",
  "orbital frontal cortex" = "\u7736\u989d\u76ae\u5c42",
  "parietal neocortex" = "\u9876\u53f6\u65b0\u76ae\u5c42",
  "posterior (caudal) superior temporal cortex (area 22c)" = "\u989e\u4e0a\u76ae\u5c42\u540e\u90e8\uff0822c \u533a\uff09",
  "posteroventral (inferior) parietal cortex" = "\u9876\u53f6\u540e\u8179\u4fa7\uff08\u4e0b\u9876\u53f6\uff09\u76ae\u5c42",
  "primary auditory cortex (core)" = "\u521d\u7ea7\u542c\u89c9\u76ae\u5c42\uff08\u6838\u5fc3\u533a\uff09",
  "primary motor cortex (area M1, area 4)" = "\u521d\u7ea7\u8fd0\u52a8\u76ae\u5c42\uff08M1/4 \u533a\uff09",
  "primary motor-sensory cortex (samples)" = "\u521d\u7ea7\u8fd0\u52a8-\u611f\u89c9\u76ae\u5c42\uff08\u6df7\u5408\u6837\u672c\uff09",
  "primary somatosensory cortex (area S1, areas 3,1,2)" = "\u521d\u7ea7\u4f53\u611f\u76ae\u5c42\uff08S1 \u533a\uff09",
  "primary visual cortex (striate cortex, area V1/17)" = "\u521d\u7ea7\u89c6\u89c9\u76ae\u5c42\uff08V1 \u533a\uff09",
  "striatum" = "\u7eb9\u72b6\u4f53",
  "temporal neocortex" = "\u989e\u53f6\u65b0\u76ae\u5c42",
  "upper (rostral) rhombic lip" = "\u4e0a\uff08\u5599\u4fa7\uff09\u83f1\u5507",
  "ventrolateral prefrontal cortex" = "\u8179\u5916\u4fa7\u524d\u989d\u53f6\u76ae\u5c42")

# Labels whose samples continue under another label at later ages.
askSuccessorLabels <- c("dorsal thalamus" = "mediodorsal nucleus of thalamus")

askRegionText <- function(x, lang) {
  if (lang != "zh") return(x)
  out <- unname(askRegionZh[x])
  ifelse(is.na(out), x, out)
}

askRegionLabel <- function(x, lang) {
  if (lang != "zh") return(x)
  zh <- unname(askRegionZh[x])
  ifelse(is.na(zh), x, paste0(zh, "\uff08", x, "\uff09"))
}

askSampleZh <- c("Metastatic" = "\u8f6c\u79fb\u7076", "Primary Solid Tumor" = "\u539f\u53d1\u7076", "Recurrent Solid Tumor" = "\u590d\u53d1\u7076",
                 "Solid Tissue Normal" = "\u6b63\u5e38\u7ec4\u7ec7", "Additional - New Primary" = "\u65b0\u53d1\u539f\u53d1\u7076",
                 "Additional Metastatic" = "\u989d\u5916\u8f6c\u79fb\u7076", "Primary Blood Derived Cancer - Peripheral Blood" = "\u5916\u5468\u8840\u80bf\u7624")

askSampleText <- function(x, lang) {
  if (lang != "zh") return(x)
  out <- unname(askSampleZh[x])
  ifelse(is.na(out), x, out)
}

askSampleLabel <- function(x, lang) {
  if (lang != "zh") return(x)
  zh <- unname(askSampleZh[x])
  ifelse(is.na(zh), x, paste0(zh, "\uff08", x, "\uff09"))
}

# Short notes for cohorts that a common cancer name maps to more than once.
askCohortNotes <- list(
  SKCM = c(en = "skin cutaneous melanoma; TCGA samples are mostly metastases",
           zh = "\u76ae\u80a4\u9ed1\u8272\u7d20\u7624\uff1bTCGA \u6837\u672c\u4ee5\u8f6c\u79fb\u7076\u4e3a\u4e3b"),
  UVM = c(en = "uveal (eye) melanoma; primary tumors only", zh = "\u8461\u8404\u819c\uff08\u773c\u5185\uff09\u9ed1\u8272\u7d20\u7624\uff1b\u53ea\u6709\u539f\u53d1\u7076"),
  LUAD = c(en = "lung adenocarcinoma", zh = "\u80ba\u817a\u764c"), LUSC = c(en = "lung squamous cell carcinoma", zh = "\u80ba\u9cde\u764c"),
  GBM = c(en = "glioblastoma (grade 4)", zh = "\u80f6\u8d28\u6bcd\u7ec6\u80de\u7624\uff084 \u7ea7\uff09"),
  LGG = c(en = "lower-grade glioma (grades 2-3)", zh = "\u4f4e\u7ea7\u522b\u80f6\u8d28\u7624\uff082-3 \u7ea7\uff09"),
  KIRC = c(en = "kidney clear cell carcinoma", zh = "\u80be\u900f\u660e\u7ec6\u80de\u764c"), KIRP = c(en = "kidney papillary carcinoma", zh = "\u80be\u4e73\u5934\u72b6\u7ec6\u80de\u764c"),
  KICH = c(en = "kidney chromophobe", zh = "\u80be\u5acc\u8272\u7ec6\u80de\u764c"), COAD = c(en = "colon adenocarcinoma", zh = "\u7ed3\u80a0\u817a\u764c"),
  READ = c(en = "rectal adenocarcinoma", zh = "\u76f4\u80a0\u817a\u764c"), ESCA = c(en = "esophageal carcinoma", zh = "\u98df\u7ba1\u764c"),
  STAD = c(en = "stomach adenocarcinoma", zh = "\u80c3\u817a\u764c"), BRCA = c(en = "breast invasive carcinoma", zh = "\u4e73\u817a\u6d78\u6da6\u6027\u764c"),
  LIHC = c(en = "liver hepatocellular carcinoma", zh = "\u809d\u7ec6\u80de\u764c"), CHOL = c(en = "cholangiocarcinoma", zh = "\u80c6\u7ba1\u764c"))

askCohortNote <- function(code, lang) {
  vapply(code, function(k) {
    note <- askCohortNotes[[k]]
    if (is.null(note)) "" else unname(note[[if (lang == "zh") "zh" else "en"]])
  }, character(1), USE.NAMES = FALSE)
}

askStageText <- function(stage, lang, short = FALSE) {
  if (lang != "zh") return(stage)
  n <- sub("^([0-9.]+).*$", "\\1", stage)
  ifelse(endsWith(stage, "pcw"), if (short) paste0(n, " \u5468") else paste0("\u53d7\u5b55\u540e ", n, " \u5468"),
  ifelse(endsWith(stage, "mos"), if (short) paste0(n, " \u4e2a\u6708") else paste0("\u51fa\u751f\u540e ", n, " \u4e2a\u6708"),
  ifelse(endsWith(stage, "yrs"), paste0(n, " \u5c81"), stage)))
}

# --- facts ------------------------------------------------------------------------

askFmt <- list(
  num = function(x) askFormat(x, 3L),
  int = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE),
  rho = function(x) sprintf("%.2f", x),
  p = function(x) format(x, digits = 2),
  pct = function(x) as.character(round(100 * x)))

askFacts <- function() {
  f <- new.env(parent = emptyenv())
  f$rows <- list()
  f
}

# Format a value for the answer and record how to recompute it from the result.
askFact <- function(f, value, expr, fmt = "num") {
  text <- askFmt[[fmt]](value)
  f$rows[[length(f$rows) + 1L]] <- data.frame(text = text, expr = expr, format = fmt, stringsAsFactors = FALSE)
  text
}

askFactTable <- function(f) {
  if (!length(f$rows)) return(data.frame(text = character(), expr = character(), format = character()))
  do.call(rbind, f$rows)
}

# --- composing answers --------------------------------------------------------------

askCompose <- function(result, lang = "zh") {
  f <- askFacts()
  task <- askOr(result$plan$task, "")
  out <- switch(task,
                dev_expression = askComposeDev(result, lang, f),
                dev_timeline = askComposeTimeline(result, lang, f),
                meth_rna = askComposeMeth(result, lang, f),
                explore = askComposeExplore(result, lang, f),
                own_table = askComposeOwn(result, lang, f),
                list(text = paste(result$statements, collapse = " "), suggestions = list()))
  # Brain atlas answers state a condition the user agreed to continue without, before the numbers.
  na <- result$plan$slots$not_applied$value
  if (length(na) && task %in% c("dev_expression", "dev_timeline")) {
    zh <- lang == "zh"
    cell <- any(grepl(askCellTypePattern, na, ignore.case = TRUE, perl = TRUE))
    note <- if (zh) {
      paste0("\u672a\u5e94\u7528\u7684\u6761\u4ef6\uff1a\u300c", paste(na, collapse = "\u300d\u300c"), "\u300d\u3002",
             if (cell) "\u6570\u636e\u53ea\u6709\u8111\u533a\u7ea7\uff08\u7ec4\u7ec7\u5757\uff09\u8868\u8fbe\uff0c\u4ee5\u4e0b\u7ed3\u679c\u4e0d\u533a\u5206\u7ec6\u80de\u7c7b\u578b\u3002" else "\u4ee5\u4e0b\u7ed3\u679c\u4e0d\u53d7\u8fd9\u4e2a\u6761\u4ef6\u9650\u5b9a\u3002")
    } else {
      paste0("Not applied: '", paste(na, collapse = "', '"), "'. ",
             if (cell) "The data give region-level (tissue) expression only; the result below does not separate cell types." else
               "The result below is not restricted by it.")
    }
    out$text <- paste0(note, if (zh) "" else " ", out$text)
  }
  out$lang <- lang
  out$facts <- askFactTable(f)
  out
}

askLower <- function(x) paste0(tolower(substr(x, 1, 1)), substring(x, 2))

askSuggestion <- function(label, keywords, plan = NULL, action = "plan", detail = "") {
  list(label = label, keywords = keywords, plan = plan, action = action, detail = detail)
}

askSuggestFinish <- function(plan, result, label) {
  askFinish(plan, list(parent = result$plan$id, question = label, local = FALSE,
                       accepted = result$plan$slots$not_applied$value))
}

askDevSuggestPlan <- function(result, tissue = NULL, stages = NULL, label = "") {
  prev <- result$plan
  slots <- prev$slots[c("genes", "org")]
  keep <- list()
  if (!is.null(tissue)) {
    slots$tissue <- list(value = tissue, origin = "suggestion")
    keep <- c(keep, list(list(column = "group", op = "in", value = "{tissue}")))
  }
  if (!is.null(stages)) {
    slots$stages <- list(value = stages, origin = "suggestion")
    keep <- c(keep, list(list(column = "stage", op = "in", value = "{stages}")))
  }
  first <- prev$steps[[1]]
  steps <- list(first)
  if (length(keep)) steps <- c(steps, list(list(id = "s2", from = first$id, keep = keep)))
  plan <- list(task = "dev_expression",
               title = paste0(paste(slots$genes$value, collapse = ", "), " in human brain development (BrainSpan)"),
               slots = slots, steps = steps, main = steps[[length(steps)]]$id)
  askSuggestFinish(plan, result, label)
}

# Stages next to 'stage' under the region's own label. When a later label
# (askSuccessorLabels) has samples within the window, that wider view is
# returned separately so it is offered as a choice, not applied silently.
askAdjacentStages <- function(region, stage, width = 2L) {
  coverage <- askBrainSpanCoverage()
  prenatal <- endsWith(stage, "pcw")
  window <- function(labels) {
    d <- coverage[coverage$group %in% labels & endsWith(coverage$stage, "pcw") == prenatal, , drop = FALSE]
    stages <- unique(d$stage[order(askStageDays(d$stage))])
    at <- match(stage, stages)
    if (is.na(at)) return(NULL)
    stages[max(1L, at - width):min(length(stages), at + width)]
  }
  own <- window(region)
  if (is.null(own)) return(NULL)
  out <- list(stages = own, labels = region)
  successor <- unname(askSuccessorLabels[region])
  if (length(successor) == 1L && !is.na(successor)) {
    both <- window(c(region, successor))
    if (any(both %in% coverage$stage[coverage$group == successor])) {
      out$successor <- list(label = successor, stages = both)
    }
  }
  out
}

# Donors per stage for each region label a plan keeps, from the BrainSpan
# coverage table, e.g. "dorsal thalamus: 9 pcw 1, 12 pcw 3 donors".
askPlanCoverage <- function(plan, lang) {
  coverage <- askBrainSpanCoverage()
  labels <- plan$slots$tissue$value
  stages <- plan$slots$stages$value
  parts <- vapply(labels, function(label) {
    d <- coverage[coverage$group == label & (is.null(stages) | coverage$stage %in% stages), , drop = FALSE]
    d <- d[order(askStageDays(d$stage)), , drop = FALSE]
    cells <- if (lang == "zh") paste0(d$stage, " ", d$donors, " \u540d") else paste0(d$stage, " ", d$donors)
    paste0(askRegionText(label, lang), if (lang == "zh") "\uff1a" else ": ",
           if (!nrow(d)) askT("no_samples_at", lang) else
             paste0(paste(cells, collapse = if (lang == "zh") "\u3001" else ", "), if (lang == "zh") "\u4f9b\u4f53" else " donors"))
  }, character(1))
  paste(parts, collapse = if (lang == "zh") "\uff1b" else "; ")
}

# The question asked before a suggestion widens to a successor label.
askChoiceQuestion <- function(s, result, lang) {
  ch <- s$choice
  details <- vapply(ch$plans, askPlanCoverage, character(1), lang = lang)
  askQuestion(ch$text, askOptions(ch$labels, details, ch$plans), "plan_choice",
              list(lang = lang, base_result = result, base_plan = result$plan))
}

askJoin <- function(x, lang) {
  if (length(x) <= 1L) return(paste(x, collapse = ""))
  if (lang == "zh") paste(x, collapse = "\u3001") else paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

askComposeDev <- function(result, lang, f) {
  zh <- lang == "zh"
  main <- result$main
  rows <- which(is.finite(main$expression))
  genes <- unique(main$gene[rows])
  text <- character()
  suggestions <- list()
  if (!length(rows)) {
    text <- if (zh) "\u6240\u9009\u8111\u533a\u548c\u65f6\u671f\u5728 BrainSpan \u4e2d\u6ca1\u6709\u8868\u8fbe\u6570\u636e\u3002" else "BrainSpan has no expression data for the selected regions and ages."
    return(list(text = text, suggestions = suggestions))
  }
  g1 <- genes[1]
  for (g in utils::head(genes, 3L)) {
    gi <- rows[main$gene[rows] == g]
    stages <- unique(main$stage[gi])
    regions <- unique(main$group[gi])
    top <- gi[which.max(main$expression[gi])]
    multi <- gi[main$donors[gi] >= 2]
    top2 <- if (length(multi)) multi[which.max(main$expression[multi])] else NA_integer_
    expr_at <- function(i) askFact(f, main$expression[i], sprintf("x$main$expression[%d]", i))
    donors_at <- function(i) askFact(f, main$donors[i], sprintf("x$main$donors[%d]", i), "int")
    gsel <- sprintf("x$main$gene == \"%s\" & is.finite(x$main$expression)", g)
    if (length(stages) == 1L && length(regions) == 1L) {
      text <- c(text, if (zh) {
        paste0("\u5728 BrainSpan ", askStageText(stages, lang), "\uff0c", askRegionText(regions, lang),
               "\u7684 ", g, " \u8868\u8fbe\u4e2d\u4f4d\u6570\u4e3a ", expr_at(top), " RPKM\uff0c\u6765\u81ea ", donors_at(top),
               " \u540d\u4f9b\u4f53\u3002")
      } else {
        paste0("At ", stages, " in BrainSpan, median ", g, " expression in ", regions, " is ", expr_at(top),
               " RPKM from ", donors_at(top), " donor", if (main$donors[top] != 1L) "s", ".")
      })
    } else if (length(stages) == 1L) {
      n <- askFact(f, length(regions), sprintf("length(unique(x$main$group[%s]))", gsel), "int")
      text <- c(text, if (zh) {
        paste0("\u5728 BrainSpan ", askStageText(stages, lang), "\u7684 ", n, " \u4e2a\u6709\u6570\u636e\u8111\u533a\u4e2d\uff0c", askRegionText(main$group[top], lang),
               "\u7684 ", g, " \u8868\u8fbe\u4e2d\u4f4d\u6570\u6700\u9ad8\uff0c\u4e3a ", expr_at(top), " RPKM\uff0c\u6765\u81ea ", donors_at(top), " \u540d\u4f9b\u4f53\u3002\u8fd9\u662f\u540c\u4e00\u65f6\u671f\u7684\u533a\u57df\u5206\u5e03\u3002")
      } else {
        paste0("Among the ", n, " BrainSpan regions with data at ", stages, ", ", main$group[top], " has the highest median ",
               g, " expression, ", expr_at(top), " RPKM from ", donors_at(top), " donor", if (main$donors[top] != 1) "s",
               ". This is the regional distribution at one age.")
      })
      if (main$donors[top] < 2 && !is.na(top2)) {
        text <- c(text, if (zh) {
          paste0("\u4f46\u5b83\u53ea\u6709 1 \u540d\u4f9b\u4f53\uff1b\u81f3\u5c11 2 \u540d\u4f9b\u4f53\u7684\u8111\u533a\u4e2d\u6700\u9ad8\u7684\u662f", askRegionText(main$group[top2], lang), "\uff08",
                 expr_at(top2), " RPKM\uff0c", donors_at(top2), " \u540d\u4f9b\u4f53\uff09\u3002")
        } else {
          paste0("It has one donor; among regions with at least 2 donors the highest is ", main$group[top2], " (",
                 expr_at(top2), " RPKM, ", donors_at(top2), " donors).")
        })
      }
    } else if (length(regions) <= 3L && length(stages) <= 10L) {
      parts <- vapply(regions, function(region) {
        ri <- gi[main$group[gi] == region]
        ri <- ri[order(askStageDays(main$stage[ri]))]
        cells <- vapply(ri, function(i) {
          if (zh) paste0(askStageText(main$stage[i], lang, short = TRUE), " ", expr_at(i), "\uff08", donors_at(i), "\uff09") else
            paste0(main$stage[i], " ", expr_at(i), " (", donors_at(i), ")")
        }, character(1))
        paste0(askRegionText(region, lang), if (zh) "\uff1a" else ": ", paste(cells, collapse = if (zh) "\u3001" else ", "))
      }, character(1))
      peak <- if (zh) {
        paste0("\u5176\u4e2d\u6700\u9ad8\u4e3a", askRegionText(main$group[top], lang), " ", askStageText(main$stage[top], lang, short = TRUE), " ",
               expr_at(top), " RPKM\uff08", donors_at(top), " \u540d\u4f9b\u4f53\uff09\u3002")
      } else {
        paste0("The highest is ", main$group[top], " at ", main$stage[top], ", ", expr_at(top), " RPKM (",
               donors_at(top), " donor", if (main$donors[top] != 1) "s", ").")
      }
      text <- c(text, if (zh) {
        paste0("BrainSpan \u4e2d ", g, " \u7684\u8868\u8fbe\u4e2d\u4f4d\u6570\uff08RPKM\uff0c\u62ec\u53f7\u5185\u4e3a\u4f9b\u4f53\u6570\uff09\u2014\u2014", paste(parts, collapse = "\uff1b"), "\u3002", peak)
      } else {
        paste0("Median BrainSpan ", g, " expression (RPKM, donors in parentheses): ", paste(parts, collapse = "; "), ". ",
               peak)
      })
      successor <- unname(askSuccessorLabels[regions])
      successor <- successor[!is.na(successor) & successor %in% regions]
      if (length(successor)) {
        later <- main$stage[gi][main$group[gi] == successor[1]]
        first_stage <- later[which.min(askStageDays(later))]
        early <- names(askSuccessorLabels)[match(successor[1], askSuccessorLabels)]
        # The coverage table shows only that the labels follow each other in time, not that they share a site.
        text <- c(text, if (zh) {
          paste0(askStageText(first_stage, lang, short = TRUE), "\u8d77\u7684\u6837\u672c\u6807\u6ce8\u4e3a\u300c", askRegionText(successor[1], lang),
                 "\u300d\uff0c\u4e0e\u300c", askRegionText(early, lang), "\u300d\u89e3\u5256\u8303\u56f4\u4e0d\u540c\uff0c\u4e0d\u80fd\u89c6\u4e3a\u540c\u4e00\u90e8\u4f4d\u7684\u5ef6\u7eed\uff0c\u4e24\u79cd\u6807\u7b7e\u5e94\u5206\u5f00\u6bd4\u8f83\u3002")
        } else {
          paste0("Samples from ", first_stage, " are labelled '", successor[1], "', which differs in anatomical scope from '",
                 early, "' and is not shown to continue the same site; compare the two labels separately.")
        })
      }
    } else {
      nreg <- askFact(f, length(regions), sprintf("length(unique(x$main$group[%s]))", gsel), "int")
      nst <- askFact(f, length(stages), sprintf("length(unique(x$main$stage[%s]))", gsel), "int")
      text <- c(text, if (zh) {
        paste0("\u5728 BrainSpan \u7684 ", nreg, " \u4e2a\u8111\u533a\u3001", nst, " \u4e2a\u65f6\u671f\u4e2d\uff0c", g, " \u8868\u8fbe\u4e2d\u4f4d\u6570\u6700\u9ad8\u7684\u662f",
               askRegionText(main$group[top], lang), " ", askStageText(main$stage[top], lang, short = TRUE), "\uff0c\u4e3a ",
               expr_at(top), " RPKM\uff08", donors_at(top), " \u540d\u4f9b\u4f53\uff09\u3002")
      } else {
        paste0("Across ", nreg, " BrainSpan regions and ", nst, " ages, the highest median ", g, " expression is in ",
               main$group[top], " at ", main$stage[top], ", ", expr_at(top), " RPKM (", donors_at(top), " donor",
               if (main$donors[top] != 1) "s", ").")
      })
      if (main$donors[top] < 2 && !is.na(top2)) {
        text <- c(text, if (zh) {
          paste0("\u81f3\u5c11 2 \u540d\u4f9b\u4f53\u7684\u5355\u5143\u4e2d\u6700\u9ad8\u4e3a", askRegionText(main$group[top2], lang), " ",
                 askStageText(main$stage[top2], lang, short = TRUE), "\uff0c", expr_at(top2), " RPKM\uff08", donors_at(top2),
                 " \u540d\u4f9b\u4f53\uff09\u3002")
        } else {
          paste0("Among cells with at least 2 donors, the highest is ", main$group[top2], " at ", main$stage[top2], ", ",
                 expr_at(top2), " RPKM (", donors_at(top2), " donors).")
        })
      }
    }
    single <- mean(main$donors[gi] == 1)
    if (single > 0 && length(gi) > 1L) {
      share <- askFact(f, single, sprintf("mean(x$main$donors[%s] == 1)", gsel), "pct")
      unit_zh <- if (length(stages) == 1L) "\u7684\u8111\u533a" else "\u7684\u533a\u57df-\u65f6\u671f\u5355\u5143"
      text <- c(text, if (zh) {
        paste0(share, "% ", unit_zh, "\u53ea\u6709 1 \u540d\u4f9b\u4f53\uff0c\u5355\u4e00\u4f9b\u4f53\u65e0\u6cd5\u533a\u5206\u53d1\u80b2\u53d8\u5316\u4e0e\u4e2a\u4f53\u5dee\u5f02\u3002")
      } else {
        paste0(share, if (length(stages) == 1L) "% of regions have one donor" else "% of region-age cells have one donor",
               ", which cannot separate development from donor differences.")
      })
    }
  }
  # Next steps from the first gene's result
  gi <- rows[main$gene[rows] == g1]
  top <- gi[which.max(main$expression[gi])]
  stages <- unique(main$stage[gi])
  regions <- unique(main$group[gi])
  region <- main$group[top]
  if (length(stages) == 1L) {
    adj <- askAdjacentStages(region, stages)
    if (!is.null(adj) && length(adj$stages) > 1L) {
      period <- if (endsWith(stages, "pcw")) (if (zh) "\u4ea7\u524d" else "prenatal") else (if (zh) "\u51fa\u751f\u540e" else "postnatal")
      label <- if (zh) {
        paste0("\u67e5\u770b", askRegionText(region, lang), "\u5728\u76f8\u90bb", period, "\u65f6\u671f\uff08", askJoin(askStageText(adj$stages, lang, TRUE), lang),
               "\uff09\u7684\u8868\u8fbe\u548c\u4f9b\u4f53\u6570")
      } else paste0("Look at ", region, " at the adjacent ", period, " ages (", paste(adj$stages, collapse = ", "), ")")
      s <- askSuggestion(label, "\u76f8\u90bb|\u524d\u540e|\u9644\u8fd1|\u90bb\u8fd1|adjacent|neighbo|nearby|surrounding|around",
                         askDevSuggestPlan(result, adj$labels, adj$stages, label))
      if (!is.null(adj$successor)) {
        # Default to the region's own label; ask before adding the successor label.
        nxt <- adj$successor
        wide <- paste(askRegionText(region, lang), "+", askRegionText(nxt$label, lang))
        own <- askBrainSpanCoverage()
        own <- own$stage[own$group == region]
        last <- own[which.max(askStageDays(own))]
        s$choice <- list(
          text = askT("adjacent_successor", lang, askRegionText(region, lang), askRegionText(nxt$label, lang), last),
          labels = c(askT("only", lang, askRegionText(region, lang)),
                     paste0(wide, if (zh) "\uff08\u4e24\u4e2a\u6807\u7b7e\u5206\u5f00\u5448\u73b0\uff09" else " (labels shown separately)")),
          plans = list(s$plan, askDevSuggestPlan(result, c(region, nxt$label), nxt$stages, paste(label, "+", nxt$label))))
      }
      suggestions <- c(suggestions, list(s))
    }
    label <- if (zh) paste0("\u67e5\u770b", askRegionText(region, lang), "\u5728\u5168\u90e8\u65f6\u671f\u7684\u8868\u8fbe") else
      paste0("Look at ", region, " across all ages")
    suggestions <- c(suggestions, list(askSuggestion(
      label, "\u5168\u90e8\u65f6\u671f|\u6240\u6709\u65f6\u671f|\u5404\u4e2a\u65f6\u671f|\u6574\u4e2a\u53d1\u80b2|\u5168\u7a0b|all ages|every age|across ages|timeline",
      askDevSuggestPlan(result, region, NULL, label))))
  } else {
    if (length(regions) > 1L) {
      label <- if (zh) paste0("\u53ea\u770b", askRegionText(region, lang), "\u5728\u5168\u90e8\u65f6\u671f\u7684\u8868\u8fbe") else
        paste0("Look at ", region, " across all ages")
      suggestions <- c(suggestions, list(askSuggestion(
        label, "\u5168\u90e8\u65f6\u671f|\u6240\u6709\u65f6\u671f|\u5404\u4e2a\u65f6\u671f|\u6574\u4e2a\u53d1\u80b2|all ages|across ages|timeline",
        askDevSuggestPlan(result, region, NULL, label))))
    }
    peak <- main$stage[top]
    label <- if (zh) paste0("\u67e5\u770b", sub("^([0-9])", " \\1", askStageText(peak, lang)), "\u65f6\u5404\u8111\u533a\u7684\u8868\u8fbe") else
      paste0("Look at every region at ", peak)
    suggestions <- c(suggestions, list(askSuggestion(
      label, "\u5404\u8111\u533a|\u6240\u6709\u8111\u533a|\u5176\u4ed6\u8111\u533a|\u522b\u7684\u8111\u533a|every region|all regions|other regions",
      askDevSuggestPlan(result, NULL, peak, label))))
  }
  if (length(suggestions)) {
    text <- c(text, if (zh) paste0("\u53ef\u4ee5\u7ee7\u7eed", suggestions[[1]]$label, "\u3002") else paste0("Next: ", askLower(suggestions[[1]]$label), "."))
  }
  list(text = paste(text, collapse = if (zh) "" else " "), suggestions = suggestions)
}

askComposeTimeline <- function(result, lang, f) {
  zh <- lang == "zh"
  main <- result$main
  text <- character()
  for (g in utils::head(unique(main$gene), 3L)) {
    gi <- which(main$gene == g & is.finite(main$expression))
    if (!length(gi)) next
    top <- gi[which.max(main$expression[gi])]
    low <- gi[which.min(main$expression[gi])]
    val <- function(i) askFact(f, main$expression[i], sprintf("x$main$expression[%d]", i))
    n <- function(i) askFact(f, main$n[i], sprintf("x$main$n[%d]", i), "int")
    text <- c(text, if (length(gi) == 1L) {
      if (zh) paste0("\u5728 Allen \u5c0f\u9f20\u53d1\u80b2\u8111\u539f\u4f4d\u6742\u4ea4\u6570\u636e\u4e2d\uff0c", g, " \u5728 ", main$stage[top], " \u7684\u8868\u8fbe\u80fd\u91cf\u4e2d\u4f4d\u6570\u4e3a ", val(top),
                     "\uff08", n(top), " \u6761\u533a\u57df\u8bb0\u5f55\uff09\u3002") else
        paste0("In the Allen Developing Mouse Brain Atlas (ISH), the median ", g, " expression energy at ",
               main$stage[top], " is ", val(top), " (", n(top), " region records).")
    } else if (zh) {
      paste0(if (!length(text)) "\u5728 Allen \u5c0f\u9f20\u53d1\u80b2\u8111\u539f\u4f4d\u6742\u4ea4\u6570\u636e\u4e2d\uff0c", g, if (!length(text)) " \u7684\u8868\u8fbe\u80fd\u91cf\uff08\u5404\u533a\u57df\u8bb0\u5f55\u7684\u4e2d\u4f4d\u6570\uff09\u5728 " else " \u5728 ", main$stage[top], " \u6700\u9ad8\uff0c\u4e3a ",
             val(top), "\uff08", n(top), " \u6761\u533a\u57df\u8bb0\u5f55\uff09\uff1b\u5728 ", main$stage[low], " \u6700\u4f4e\uff0c\u4e3a ", val(low), "\uff08", n(low), " \u6761\uff09\u3002")
    } else {
      paste0(if (!length(text)) paste0("In the Allen Developing Mouse Brain Atlas (ISH), median ", g, " expression energy is highest at ") else
        paste0(g, " is highest at "),
             main$stage[top], ", ", val(top), " (", n(top), " region records), and lowest at ", main$stage[low], ", ",
             val(low), " (", n(low), ").")
    })
  }
  text <- c(text, if (zh) "ISH \u80fd\u91cf\u662f\u6b63\u5e38\u53d1\u80b2\u4e2d\u7684\u533a\u57df\u7ea7\u4fe1\u53f7\uff0c\u4e0d\u80fd\u6307\u8ba4\u7ec6\u80de\u7c7b\u578b\u3002" else
    "ISH energy is a region-level signal from normal development; it does not assign cell types.")
  genes <- result$plan$slots$genes$value
  counterpart <- toupper(genes)
  label <- if (zh) paste0("\u67e5\u770b\u4eba\u7c7b\u5bf9\u5e94\u57fa\u56e0 ", paste(counterpart, collapse = "\u3001"), " \u5728 BrainSpan \u4e2d\u7684\u53d1\u80b2\u8868\u8fbe") else
    paste0("Look at the human counterparts ", paste(counterpart, collapse = ", "), " in BrainSpan")
  plan <- askTemplateDev(counterpart, "human", result$plan$id, "human", "counterpart by gene symbol; verify orthology")
  suggestions <- list(askSuggestion(label, "\u4eba\u7c7b|\u4eba\u7684|\u5bf9\u5e94\u57fa\u56e0|human|counterpart", plan))
  if (!is.null(result$plan$slots$stages)) {
    label2 <- if (zh) "\u67e5\u770b\u5168\u90e8\u5c0f\u9f20\u65f6\u671f" else "Look at all mouse ages"
    p2 <- askTemplateDev(genes, "mouse", result$plan$id, "all-ages", "user")
    suggestions <- c(suggestions, list(askSuggestion(label2, "\u5168\u90e8\u65f6\u671f|\u6240\u6709\u65f6\u671f|\u6240\u6709\u5e74\u9f84|all (the )?(mouse )?ages|every age", p2)))
  }
  text <- c(text, if (zh) paste0("\u53ef\u4ee5\u7ee7\u7eed", label, "\u3002") else paste0("Next: ", askLower(label), "."))
  list(text = paste(text, collapse = if (zh) "" else " "), suggestions = suggestions)
}

askMethPopulation <- function(plan, lang) {
  zh <- lang == "zh"
  site <- any(grepl("\u8f6c\u79fb|metasta", askOr(plan$slots$not_applied$value, character()), ignore.case = TRUE))
  type <- plan$slots$sample_type$value
  exclude <- plan$slots$exclude_sample_type$value
  if (!is.null(type) && nzchar(type)) {
    words <- askSampleText(type, lang)
    if (site && type == "Metastatic") return(if (zh) "\u5168\u90e8\u8f6c\u79fb\u7076" else "all metastatic samples")
    return(if (zh) paste0(words, "\u6837\u672c") else paste(type, "samples"))
  }
  if (length(exclude)) {
    return(if (zh) paste0("\u6392\u9664", askJoin(askSampleText(exclude, lang), lang), "\u540e\u7684\u6837\u672c") else
      paste0("samples other than ", paste(exclude, collapse = ", ")))
  }
  ""
}

askComposeMeth <- function(result, lang, f) {
  zh <- lang == "zh"
  plan <- result$plan
  gene <- plan$slots$genes$value
  study <- plan$slots$study$value
  probe <- plan$slots$probe$value
  s <- result$main$summary
  text <- character()
  population <- askMethPopulation(plan, lang)
  direction <- function(r) {
    if (abs(r) < 0.1) (if (zh) "\u51e0\u4e4e\u4e0d\u76f8\u5173" else "almost no correlation") else if (r < 0) (if (zh) "\u8d1f\u76f8\u5173" else "a negative correlation") else
      (if (zh) "\u6b63\u76f8\u5173" else "a positive correlation")
  }
  piece <- function(i) {
    est <- askFact(f, s$estimate[i], sprintf("x$main$summary$estimate[%d]", i), "rho")
    pairs <- askFact(f, s$pairs[i], sprintf("x$main$summary$pairs[%d]", i), "int")
    extra <- if (!is.null(s$lower) && is.finite(s$lower[i])) {
      lo <- askFact(f, s$lower[i], sprintf("x$main$summary$lower[%d]", i), "rho")
      hi <- askFact(f, s$upper[i], sprintf("x$main$summary$upper[%d]", i), "rho")
      if (zh) paste0("95% \u7f6e\u4fe1\u533a\u95f4 ", lo, " \u81f3 ", hi, "\uff0c") else paste0("95% CI ", lo, " to ", hi, ", ")
    } else if (!is.null(s$p) && is.finite(s$p[i])) {
      paste0("P = ", askFact(f, s$p[i], sprintf("x$main$summary$p[%d]", i), "p"), if (zh) "\uff0c" else ", ")
    } else ""
    paste0("Spearman \u03c1 = ", est, if (zh) "\uff08" else " (", extra, pairs, if (zh) " \u5bf9\u6837\u672c\uff09" else " pairs)")
  }
  if (is.null(s$group) || nrow(s) == 1L) {
    where <- if (nzchar(population)) (if (zh) paste0(" \u7684", population) else paste0(", ", population)) else (if (zh) " " else "")
    text <- c(text, if (zh) {
      paste0("\u5728 TCGA ", study, where, "\u4e2d\uff0c", gene, " \u63a2\u9488 ", probe, " \u7684\u7532\u57fa\u5316\u4e0e RNA \u8868\u8fbe\u5448", direction(s$estimate[1]),
             "\uff0c", piece(1), "\u3002")
    } else {
      paste0("In TCGA ", study, where, ", ", gene, " methylation at ", probe, " shows ", direction(s$estimate[1]),
             " with RNA expression, ", piece(1), ".")
    })
    largest <- NULL
  } else {
    parts <- vapply(seq_len(nrow(s)), function(i) paste0(askSampleText(s$group[i], lang), if (zh) " " else ": ", piece(i)),
                    character(1))
    where <- if (nzchar(population)) (if (zh) paste0(" \u7684", population) else paste0(", ", population)) else (if (zh) " " else "")
    text <- c(text, if (zh) {
      paste0("\u5728 TCGA ", study, where, "\u4e2d\uff0c", gene, " \u63a2\u9488 ", probe, " \u7684\u7532\u57fa\u5316\u4e0e RNA \u8868\u8fbe\u6309\u6837\u672c\u7c7b\u578b\u5206\u522b\u8ba1\u7b97\uff1a",
             paste(parts, collapse = "\uff1b"), "\u3002")
    } else {
      paste0("In TCGA ", study, where, ", ", gene, " methylation at ", probe, " vs RNA by sample type: ",
             paste(parts, collapse = "; "), ".")
    })
    ok <- is.finite(s$estimate)
    if (sum(ok) > 1L && length(unique(sign(s$estimate[ok]))) == 1L) {
      text <- c(text, if (zh) "\u5404\u7ec4\u65b9\u5411\u4e00\u81f4\u3002" else "The direction agrees across groups.")
    }
    largest <- s$group[which.max(s$pairs)]
  }
  if (any(s$excluded > 0, na.rm = TRUE)) {
    ex <- askFact(f, sum(s$excluded, na.rm = TRUE), "sum(x$main$summary$excluded, na.rm = TRUE)", "int")
    text <- c(text, if (zh) paste0("\u53e6\u6709 ", ex, " \u4e2a\u6837\u672c\u7f3a\u5c11\u914d\u5bf9\u6d4b\u91cf\uff0c\u672a\u7eb3\u5165\u3002") else
      paste0(ex, " samples lacked paired measurements and were excluded."))
  }
  na <- plan$slots$not_applied$value
  if (length(na)) {
    text <- c(text, if (zh) {
      paste0("\u4f60\u8981\u6c42\u7684\u300c", paste(na, collapse = "\u300d\u300c"), "\u300d\u672a\u80fd\u9650\u5b9a\uff0c\u7ed3\u679c\u6db5\u76d6", if (nzchar(population)) population else "\u5168\u90e8\u6837\u672c", "\u3002")
    } else {
      paste0("Your condition '", paste(na, collapse = "', '"), "' could not be applied; the result covers ",
             if (nzchar(population)) population else "all samples", ".")
    })
  }
  text <- c(text, if (zh) "\u8fd9\u662f\u6837\u672c\u95f4\u7684\u6a2a\u65ad\u9762\u76f8\u5173\uff0c\u4e0d\u80fd\u8bf4\u660e\u7532\u57fa\u5316\u8c03\u63a7\u8868\u8fbe\uff1b\u80bf\u7624\u7eaf\u5ea6\u672a\u6821\u6b63\u3002" else
    "This is a cross-sectional association between samples; it does not show that methylation regulates expression, and tumor purity is not adjusted.")
  suggestions <- list(askSuggestion(if (zh) "\u6362\u4e00\u4e2a\u63a2\u9488\uff0c\u4fdd\u7559\u961f\u5217\u548c\u6837\u672c\u8303\u56f4" else "Switch to another probe, keeping the cohort and samples",
                                    "\u63a2\u9488|probe", action = "probe"))
  if (is.null(s$group) && !is.null(plan$slots$sample_type)) {
    label <- if (zh) "\u6bd4\u8f83\u5404\u6837\u672c\u7c7b\u578b\uff08\u5206\u522b\u8ba1\u7b97\uff09" else "Compare sample types (each analyzed separately)"
    p <- list(task = "meth_rna", title = paste0(gene, " methylation and RNA in TCGA ", study),
              slots = plan$slots[c("genes", "study", "probe")],
              steps = list(plan$steps[[1]], list(id = "s2", call = "genCor", seed = 247L,
                                                  args = list(data = list(step = plan$steps[[1]]$id),
                                                              x = "methylation_{probe}", y = "expression_{genes}",
                                                              by = "sample_type"),
                                                  note = "Sample types differ in composition, so they are analyzed separately")),
              main = "s2")
    suggestions <- c(suggestions, list(askSuggestion(label, "\u5404\u6837\u672c\u7c7b\u578b|\u6837\u672c\u7c7b\u578b|\u6bd4\u8f83|compare|each sample type|sample types",
                                                     askSuggestFinish(p, result, label))))
  } else if (!is.null(largest)) {
    label <- if (zh) paste0("\u53ea\u770b", askSampleText(largest, lang), "\u5e76\u7ed9\u51fa P \u503c") else paste0("Only ", largest, ", with a P value")
    slots <- plan$slots[c("genes", "study", "probe")]
    slots$sample_type <- list(value = largest, origin = "suggestion")
    p <- list(task = "meth_rna", title = paste0(gene, " methylation and RNA in TCGA ", study), slots = slots,
              steps = list(plan$steps[[1]],
                           list(id = "s2", from = plan$steps[[1]]$id,
                                keep = list(list(column = "sample_type", op = "equals", value = "{sample_type}"))),
                           list(id = "s3", call = "genCor", args = list(data = list(step = "s2"), x = "methylation_{probe}",
                                                                        y = "expression_{genes}"))),
              main = "s3")
    words <- paste0(askSampleText(largest, lang), "|", gsub(" ", ".", largest),
                    "|\u6700\u5927\u7684?(\u4e00|\u90a3)?\u7ec4|\u6837\u672c\u6700\u591a|largest|biggest|\\bP[ -]?(\u503c|value)|\u663e\u8457\u6027")
    suggestions <- c(suggestions, list(askSuggestion(label, words, askSuggestFinish(p, result, label))))
  }
  text <- c(text, if (zh) paste0("\u53ef\u4ee5\u7ee7\u7eed", suggestions[[1]]$label, "\u3002") else paste0("Next: ", askLower(suggestions[[1]]$label), "."))
  list(text = paste(text, collapse = if (zh) "" else " "), suggestions = suggestions)
}

askComposeExplore <- function(result, lang, f) {
  zh <- lang == "zh"
  plan <- result$plan
  genes <- plan$slots$genes$value
  org <- plan$slots$org$value
  other <- if (org == "mouse") "human" else "mouse"
  ids <- result$tables$ids
  mapped <- if (is.data.frame(ids)) unique(ids$input_id[!is.na(ids[[ncol(ids)]])]) else character()
  counterpart <- askCounterpartGenes(genes, org)
  org_zh <- c(human = "\u4eba", mouse = "\u5c0f\u9f20")
  m <- askFact(f, length(mapped), "length(unique(x$tables$ids$input_id[!is.na(x$tables$ids[[ncol(x$tables$ids)]])]))", "int")
  n <- askFact(f, length(genes), "length(x$plan$slots$genes$value)", "int")
  status <- function(table) {
    if (!is.data.frame(table) || !"status" %in% names(table)) return("")
    ok <- length(unique(table$input_id[table$status == "available"]))
    paste0(ok, "/", length(unique(table$input_id)))
  }
  labels <- if (zh) c(
    paste0(askJoin(genes, lang), " \u5728", org_zh[[org]], "\u8111\u53d1\u80b2\u4e2d\u4f55\u65f6\u3001\u4f55\u5904\u8868\u8fbe\uff1f\uff08", if (org == "mouse") "Allen \u5c0f\u9f20\u53d1\u80b2\u56fe\u8c31" else "BrainSpan",
           "\uff0c\u6709\u6570\u636e ", status(result$tables$status_self), "\uff09"),
    "\u5b83\u4eec\u5728\u6211\u81ea\u5df1\u7684\u5b9e\u9a8c\u91cc\u6709\u53d8\u5316\u5417\uff1f\uff08\u9700\u8981\u4f60\u7684\u8868\u683c\uff0c\u53ea\u5728\u672c\u673a\u8bfb\u53d6\uff09",
    paste0(org_zh[[other]], "\u5bf9\u5e94\u57fa\u56e0 ", askJoin(counterpart, lang), " \u7684\u53d1\u80b2\u8868\u8fbe\u662f\u5426\u4e00\u81f4\uff1f\uff08\u6709\u6570\u636e ",
           status(result$tables$status_other), "\uff09"),
    "\u6270\u52a8\u5b9e\u9a8c\u62a5\u9053\u8fc7\u54ea\u4e9b\u8c03\u63a7\u56e0\u5b50\u6216\u9776\u57fa\u56e0\uff1f\uff08\u5c1a\u672a\u63a5\u5165 genAsk\uff09",
    "\u6211\u7684\u7814\u7a76\u80cc\u666f\u4e0b\u5df2\u6709\u54ea\u4e9b\u6587\u732e\uff1f\uff08\u5c1a\u672a\u63a5\u5165 genAsk\uff09")
  else c(
    paste0("When and where are ", askJoin(genes, lang), " expressed during ", org, " brain development? (",
           if (org == "mouse") "Allen mouse atlas" else "BrainSpan", ", data for ", status(result$tables$status_self), ")"),
    "Do they change in my own experiment? (needs your table; read on this computer only)",
    paste0("Do the ", other, " counterparts ", askJoin(counterpart, lang), " show the same development pattern? (data for ",
           status(result$tables$status_other), ")"),
    "Which regulators or targets were reported in perturbation studies? (not yet in genAsk)",
    "What has been published on these genes in my context? (not yet in genAsk)")
  suggestions <- list(
    askSuggestion(labels[1], "\u53d1\u80b2|\u4f55\u65f6|\u4f55\u5904|development|when and where", result$choice_plans[["1"]]),
    askSuggestion(labels[2], "\u6211\u7684\u6570\u636e|\u6211\u7684\u5b9e\u9a8c|\u81ea\u5df1\u7684|\u8868\u683c|own data|my table|my experiment", action = "own_table"),
    askSuggestion(labels[3], "\u5bf9\u5e94\u57fa\u56e0|\u4eba\u7c7b|\u5c0f\u9f20|human|mouse|counterpart", result$choice_plans[["3"]]),
    askSuggestion(labels[4], "\u8c03\u63a7|\u9776\u57fa\u56e0|regulat|target", action = "unavailable"),
    askSuggestion(labels[5], "\u6587\u732e|\u8bba\u6587|pubmed|literature|publish", action = "unavailable"))
  study <- plan$slots$study$value
  if (!is.null(study) && org == "human") {
    # The cohort the user named comes first; methylation-RNA pairs one gene at a time.
    label <- if (zh) paste0(genes[1], " \u5728 TCGA ", study, " \u4e2d\u7684\u7532\u57fa\u5316\u4e0e RNA \u8868\u8fbe\u662f\u5426\u76f8\u5173\uff1f\uff08\u4e00\u6b21\u4e00\u4e2a\u57fa\u56e0\uff09") else
      paste0("Is ", genes[1], " methylation related to its RNA expression in TCGA ", study, "? (one gene at a time)")
    suggestions <- c(list(askSuggestion(label, paste0("\u7532\u57fa\u5316|TCGA|methyl|", study), action = "meth",
                                        detail = list(gene = genes[1], study = study))), suggestions)
  }
  text <- if (zh) {
    paste0(askJoin(genes, lang), " \u4e2d ", m, "/", n, " \u4e2a\u57fa\u56e0\u80fd\u6620\u5c04\u5230", org_zh[[org]], "\u7684 Entrez ID\uff08\u7269\u79cd",
           if (plan$slots$org$origin == "inferred") "\u7531\u57fa\u56e0\u5199\u6cd5\u63a8\u65ad" else "\u7531\u4f60\u6307\u5b9a", "\uff09\u3002\u53ef\u4ee5\u76f4\u63a5\u505a\u4e0b\u9762\u7684\u7814\u7a76\u95ee\u9898\uff0c\u56de\u590d\u300c\u505a\u7b2c\u4e00\u4e2a\u300d\u5373\u53ef\u5f00\u59cb\u3002")
  } else {
    paste0(m, " of ", n, " genes map to ", org, " Entrez IDs (species ",
           if (plan$slots$org$origin == "inferred") "inferred from the symbols" else "as you stated",
           "). Pick one of the questions below, e.g. reply \"the first one\".")
  }
  if (length(genes) < 10L) {
    text <- paste0(text, if (zh) "\u57fa\u56e0\u6570\u5c11\u4e8e 10 \u4e2a\uff0c\u4e0d\u5efa\u8bae\u505a\u5bcc\u96c6\u5206\u6790\u3002" else " Fewer than 10 genes: enrichment analysis is not advised.")
  }
  context <- plan$slots$context$value
  if (length(context)) {
    text <- paste0(text, if (zh) paste0("\u5df2\u8bb0\u5f55\u300c", paste(context, collapse = "\u300d\u300c"), "\u300d\uff0c\u9009\u5b9a\u95ee\u9898\u540e\u53ef\u4ee5\u518d\u9650\u5b9a\u3002") else
      paste0(" Recorded '", paste(context, collapse = "', '"), "'; refine after choosing a question."))
  }
  list(text = text, suggestions = suggestions)
}

askComposeOwn <- function(result, lang, f) {
  zh <- lang == "zh"
  genes <- result$plan$slots$genes$value
  gene_col <- result$plan$slots$gene_col$value
  found <- askFact(f, length(intersect(genes, result$main[[gene_col]])),
                   sprintf("length(intersect(x$plan$slots$genes$value, x$main[[\"%s\"]]))", gene_col), "int")
  rows <- askFact(f, nrow(result$main), "nrow(x$main)", "int")
  absent <- setdiff(genes, result$main[[gene_col]])
  text <- if (zh) paste0(found, "/", length(genes), " \u4e2a\u57fa\u56e0\u51fa\u73b0\u5728\u4f60\u7684\u8868\u683c\u4e2d\uff08", rows, " \u884c\uff09\u3002",
                         if (length(absent)) paste0("\u672a\u51fa\u73b0\uff1a", paste(absent, collapse = "\u3001"), "\uff1b\u672a\u51fa\u73b0\u8868\u793a\u672a\u68c0\u6d4b\u6216\u88ab\u8fc7\u6ee4\uff0c\u4e0d\u7b49\u4e8e\u6ca1\u6709\u53d8\u5316\u3002")) else
    paste0(found, " of ", length(genes), " genes appear in your table (", rows, " rows).",
           if (length(absent)) paste0(" Not in the table: ", paste(absent, collapse = ", "), "; absent means not tested or filtered, not zero change."))
  list(text = text, suggestions = list())
}

# --- what changed between two plans ---------------------------------------------------

askSlotNames <- list(
  genes = c(en = "genes", zh = "\u57fa\u56e0"), org = c(en = "species", zh = "\u7269\u79cd"), study = c(en = "cohort", zh = "\u961f\u5217"),
  probe = c(en = "probe", zh = "\u63a2\u9488"), sample_type = c(en = "sample type", zh = "\u6837\u672c\u7c7b\u578b"),
  exclude_sample_type = c(en = "excluded sample type", zh = "\u6392\u9664\u7684\u6837\u672c\u7c7b\u578b"), tissue = c(en = "region", zh = "\u8111\u533a"),
  exclude_tissue = c(en = "excluded region", zh = "\u6392\u9664\u7684\u8111\u533a"), stages = c(en = "ages", zh = "\u65f6\u671f"),
  stage_suffix = c(en = "ages", zh = "\u65f6\u671f"), not_applied = c(en = "not applied", zh = "\u672a\u5e94\u7528\u7684\u6761\u4ef6"),
  method = c(en = "method", zh = "\u65b9\u6cd5"))

askMethod <- function(plan, lang) {
  zh <- lang == "zh"
  cor <- Filter(function(s) identical(s$call, "genCor"), plan$steps)
  if (length(cor)) {
    by <- cor[[1]]$args$by
    return(if (!is.null(by)) (if (zh) "\u6309\u6837\u672c\u7c7b\u578b\u5206\u522b\u505a Spearman \u76f8\u5173" else "Spearman correlation by sample type") else
      (if (zh) "Spearman \u76f8\u5173" else "Spearman correlation"))
  }
  if (identical(plan$task, "dev_expression")) return(if (zh) "BrainSpan \u533a\u57df\u00d7\u65f6\u671f\u4e2d\u4f4d\u8868\u8fbe" else "BrainSpan median by region and age")
  if (identical(plan$task, "dev_timeline")) return(if (zh) "Allen ISH \u5404\u65f6\u671f\u4e2d\u4f4d\u80fd\u91cf" else "Allen ISH median by age")
  ""
}

askSlotValue <- function(name, value, lang) {
  if (is.null(value)) return("")
  if (name == "stage_suffix" && identical(value, "pcw")) return(if (lang == "zh") "\u5168\u90e8\u4ea7\u524d\u65f6\u671f" else "all prenatal ages")
  if (name %in% c("tissue", "exclude_tissue")) value <- askRegionText(value, lang)
  if (name == "org" && lang == "zh") value <- unname(c(human = "\u4eba", mouse = "\u5c0f\u9f20")[value])
  if (name %in% c("sample_type", "exclude_sample_type")) value <- askSampleText(value, lang)
  if (name == "stages") {
    value <- value[order(askStageDays(value))]
    if (length(value) > 3L) {
      return(paste0(value[1], "\u2013", value[length(value)], if (lang == "zh") paste0("\uff08", length(value), " \u4e2a\uff09") else
        paste0(" (", length(value), ")")))
    }
  }
  paste(value, collapse = if (lang == "zh") "\u3001" else ", ")
}

askChanges <- function(old, new, lang = "zh") {
  if (is.null(old) || is.null(new)) return(NULL)
  family <- function(task) if (task %in% c("dev_expression", "dev_timeline")) "dev" else task
  if (!identical(family(askOr(old$task, "")), family(askOr(new$task, "")))) return(NULL)
  zh <- lang == "zh"
  skip <- c("counterpart_genes", "context", "gene_col")
  value <- function(plan, name) {
    if (name == "method") return(askMethod(plan, lang))
    if (name %in% c("stages", "stage_suffix")) {
      s <- plan$slots$stages$value
      if (is.null(s) && !is.null(plan$slots$stage_suffix)) return(askSlotValue("stage_suffix", "pcw", lang))
      return(askSlotValue("stages", s, lang))
    }
    askSlotValue(name, plan$slots[[name]]$value, lang)
  }
  names_all <- unique(c(names(old$slots), names(new$slots), "method"))
  names_all <- setdiff(names_all, skip)
  names_all[names_all == "stage_suffix"] <- "stages"
  names_all <- unique(names_all)
  label <- function(n) unname(askOr(askSlotNames[[n]], c(en = n, zh = n))[[if (zh) "zh" else "en"]])
  changed <- character()
  kept <- character()
  for (n in names_all) {
    a <- value(old, n)
    b <- value(new, n)
    if (identical(a, b)) {
      if (nzchar(a)) kept <- c(kept, paste0(label(n), " ", a))
    } else if (identical(n, "tissue") && !nzchar(a)) {
      changed <- c(changed, paste0(label(n), if (zh) "\uff1a\u4ec5\u4fdd\u7559 " else ": restricted to ", b))
    } else if (!nzchar(a)) {
      changed <- c(changed, paste0(label(n), if (zh) "\uff1a\u65b0\u589e " else ": added ", b))
    } else if (!nzchar(b)) {
      changed <- c(changed, paste0(label(n), if (zh) "\uff1a\u53d6\u6d88 " else ": removed ", a))
    } else {
      changed <- c(changed, paste0(label(n), if (zh) " " else " ", a, " \u2192 ", b))
    }
  }
  text <- if (zh) {
    paste0("\u6539\u52a8\uff1a", if (length(changed)) paste(changed, collapse = "\uff1b") else "\u65e0", "\u3002",
           if (length(kept)) paste0("\u6cbf\u7528\uff1a", paste(kept, collapse = "\uff1b"), "\u3002"))
  } else {
    paste0("Changed: ", if (length(changed)) paste(changed, collapse = "; ") else "nothing", ".",
           if (length(kept)) paste0(" Kept: ", paste(kept, collapse = "; "), "."))
  }
  list(changed = changed, kept = kept, text = text)
}

# --- printing -----------------------------------------------------------------------------

askPrintAnswer <- function(x) {
  a <- x$answer
  zh <- identical(a$lang, "zh")
  if (!is.null(x$changes)) cat(x$changes$text, "\n\n", sep = "")
  cat(paste(strwrap(a$text, width = if (zh) 1000L else 90L), collapse = "\n"), "\n", sep = "")
  if (length(a$suggestions)) {
    cat(if (zh) "\n\u53ef\u4ee5\u7ee7\u7eed\uff08\u56de\u590d\u7f16\u53f7\u6216\u76f4\u63a5\u8bf4\uff09\uff1a\n" else "\nYou can continue (reply with a number or in words):\n")
    for (i in seq_along(a$suggestions)) cat(sprintf("  %d. %s\n", i, a$suggestions[[i]]$label))
  }
  src <- x$versions
  if (NROW(src)) {
    line <- paste(unique(paste0(ifelse(is.na(src$source), src$call, src$source), " (", ifelse(is.na(src$retrieved), "", src$retrieved),
                                ifelse(src$mode == "reused", if (zh) "\uff0c\u590d\u7528\u5df2\u8bfb\u53d6\u7684\u6570\u636e" else ", reused", ""), ")")),
                  collapse = "; ")
    cat(if (zh) "\n\u6570\u636e\uff1a" else "\nData: ", line, "\n", sep = "")
  }
  # Point at the table itself: a correlation result keeps its table in $summary.
  table_path <- if (!is.data.frame(x$main) && is.data.frame(x$main$summary)) "x$main$summary" else "x$main"
  main_rows <- if (is.data.frame(x$main)) nrow(x$main) else if (is.data.frame(x$main$summary)) nrow(x$main$summary) else NA
  cat(if (zh) sprintf("\u4e3b\u7ed3\u679c %s\uff08%s \u884c\uff09\uff1b\u6570\u5b57\u51fa\u5904 x$answer$facts\uff1b\u6765\u6e90\u4e0e\u7248\u672c x$versions\uff1b\u590d\u8dd1\u811a\u672c cat(x$code)\u3002\n", table_path, main_rows) else
    sprintf("Main table %s (%s rows); where each number comes from: x$answer$facts; versions: x$versions; script: cat(x$code).\n",
            table_path, main_rows))
  if (length(x$plan$notes)) cat(paste0(askT("note", a$lang), x$plan$notes, "\n"), sep = "")
  invisible(x)
}
