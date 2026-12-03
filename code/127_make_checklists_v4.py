# -*- coding: utf-8 -*-
"""127_make_checklists_v4.py — build filled STARD 2015 + TRIPOD+AI checklists docx.
Item texts are quoted verbatim from the official checklists:
- STARD 2015 (Bossuyt et al., BMJ 2015;351:h5527)
- TRIPOD+AI (Collins et al., BMJ 2024;385:e078378, checklist v. 11-Jan-2024)"""
import os, sys
import docx
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "Reporting_checklists_STARD_TRIPOD.docx")

doc = docx.Document()
style = doc.styles["Normal"]
style.font.name = "Times New Roman"
style.font.size = Pt(9.5)

def H(text, size=12, space_before=14):
    p = doc.add_paragraph()
    r = p.add_run(text); r.bold = True; r.font.size = Pt(size)
    p.paragraph_format.space_before = Pt(space_before)
    return p

def P(text, size=9.5):
    p = doc.add_paragraph()
    r = p.add_run(text); r.font.size = Pt(size)
    return p

def add_table(rows):
    t = doc.add_table(rows=1, cols=4)
    t.style = "Table Grid"
    hdr = t.rows[0].cells
    for i, h in enumerate(["Section & Topic", "No", "Checklist item", "Reported in"]):
        hdr[i].text = ""
        r = hdr[i].paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(9)
    for sec, no, item, rep in rows:
        c = t.add_row().cells
        for i, v in enumerate([sec, no, item, rep]):
            c[i].text = ""
            r = c[i].paragraphs[0].add_run(v); r.font.size = Pt(8.5)
            if i == 2 and (v.startswith("N/A")):
                r.italic = True
    for w, col in zip([Cm(2.6), Cm(1.1), Cm(7.6), Cm(5.4)], t.columns):
        for cell in col.cells:
            cell.width = w
    return t

H("Reporting checklists — CBM submission (v4)", 13, 0)
P("Manuscript: \"A fixed-weight four-gene transcriptomic panel for prostate cancer diagnosis and a "
  "compartment-aware de-biasing operator for target selection\". Completed using the official item texts of "
  "STARD 2015 (Bossuyt et al., BMJ 2015;351:h5527) and TRIPOD+AI (Collins et al., BMJ 2024;385:e078378). "
  "Section names refer to the manuscript; S = supplementary.")

# ================= STARD 2015 =================
H("Part 1 — STARD 2015 checklist (30 items)", 12)
stard = [
 ("TITLE OR ABSTRACT", "1", "Identification as a study of diagnostic accuracy using at least one measure of accuracy (such as sensitivity, specificity, predictive values, or AUC)", "Title and Abstract (AUC 0.943 reported)"),
 ("ABSTRACT", "2", "Structured summary of study design, methods, results, and conclusions", "Abstract (Background / Methods / Results / Conclusions)"),
 ("INTRODUCTION", "3", "Scientific and clinical background, including the intended use and clinical role of the index test", "Background, paragraphs 1–3 (adjunct to histopathology around the equivocal gland; add-on role to AMACR IHC / PCA3)"),
 ("INTRODUCTION", "4", "Study objectives and hypotheses", "Background, final paragraph (two objectives: diagnostic panel; direction-aware target core)"),
 ("METHODS — Study design", "5", "Whether data collection was planned before the index test and reference standard were performed (prospective study) or after (retrospective study)", "Methods, \"Data sources and study design\": retrospective analysis of publicly deposited cohorts; Fig. S6"),
 ("METHODS — Participants", "6", "Eligibility criteria", "Methods, \"Data sources and study design\" (GSE accessions; samples with tumour/benign designation and expression data)"),
 ("METHODS — Participants", "7", "On what basis potentially eligible participants were identified (such as symptoms, results from previous tests, inclusion in registry)", "Methods, \"Data sources and study design\" (complete series as deposited in GEO; no participant-level re-selection)"),
 ("METHODS — Participants", "8", "Where and when potentially eligible participants were identified (setting, location and dates)", "Methods, \"Data sources and study design\" (Cambridge/Stockholm cohorts of GSE70770; discovery cohorts as deposited; original publication [18])"),
 ("METHODS — Participants", "9", "Whether participants formed a consecutive, random or convenience series", "Methods, \"Data sources and study design\": full convenience series as deposited; all eligible samples analysed"),
 ("METHODS — Test methods", "10a", "Index test, in sufficient detail to allow replication", "Methods, \"Diagnostic modelling...\" and \"Robustness...\": four genes (AMACR, PCA3, HOXC6, HPN), fixed equal weights, within-cohort z-scores; Fig. S6 and Code availability"),
 ("METHODS — Test methods", "10b", "Reference standard, in sufficient detail to allow replication", "Methods, \"Data sources and study design\": histopathological tumour/benign designation provided by the source studies (microdissection or pathological review)"),
 ("METHODS — Test methods", "11", "Rationale for choosing the reference standard (if alternatives exist)", "Methods, \"Data sources and study design\" (histopathology is the clinical reference standard for prostate tissue diagnosis, Background paragraph 1)"),
 ("METHODS — Test methods", "12a", "Definition of and rationale for test positivity cut-offs or result categories of the index test, distinguishing pre-specified from exploratory", "Methods, \"Diagnostic modelling...\": pre-specified zero-parameter threshold (score > 0); ROC/AUC reported without threshold optimisation; 2×2 at that threshold in Table S22"),
 ("METHODS — Test methods", "12b", "Definition of and rationale for test positivity cut-offs or result categories of the reference standard, distinguishing pre-specified from exploratory", "Binary tumour/benign labels as deposited by the source studies (pre-specified)"),
 ("METHODS — Test methods", "13a", "Whether clinical information and reference standard results were available to the performers/readers of the index test", "N/A — retrospective, fully computational index test; labels entered only as class variables (Methods, \"Data sources and study design\")"),
 ("METHODS — Test methods", "13b", "Whether clinical information and index test results were available to the assessors of the reference standard", "N/A — reference standard assigned in the source studies before this analysis"),
 ("METHODS — Analysis", "14", "Methods for estimating or comparing measures of diagnostic accuracy", "Methods, \"Diagnostic modelling, outcome analysis and statistics\" (pROC, DeLong CIs and paired tests, BH correction, calibration, DCA, permutation)"),
 ("METHODS — Analysis", "15", "How indeterminate index test or reference standard results were handled", "Methods: samples without binary labels (Stockholm) excluded from diagnostic analysis; no indeterminate index-test results arise from the continuous score"),
 ("METHODS — Analysis", "16", "How missing data on the index test and reference standard were handled", "Methods, \"Diagnostic modelling...\" (probes without gene annotation dropped; samples lacking labels or follow-up excluded; PSA missing in benign specimens noted)"),
 ("METHODS — Analysis", "17", "Any analyses of variability in diagnostic accuracy, distinguishing pre-specified from exploratory", "Pre-specified: platform transfer (Cambridge), single-sample scores (Table S20). Exploratory: Stockholm prognostic analysis"),
 ("METHODS — Analysis", "18", "Intended sample size and how it was determined", "Methods: fixed public cohort sizes used in full; permutation analysis quantifies effective separation (Table S21); no a priori power calculation (retrospective)"),
 ("RESULTS — Participants", "19", "Flow of participants, using a diagram", "Fig. S6 (STARD-style flow diagram); Table S22 companion counts"),
 ("RESULTS — Participants", "20", "Baseline demographic and clinical characteristics of participants", "Limited by public de-identification: sample type and cohort composition reported in Methods and Fig. 6; Gleason/PSA described where available (Stockholm, Table S15); age/ethnicity not available in all series"),
 ("RESULTS — Participants", "21a", "Distribution of severity of disease in those with the target condition", "N/A — grade/stage not consistently deposited; noted as limitation (Discussion)"),
 ("RESULTS — Participants", "21b", "Distribution of alternative diagnoses in those without the target condition", "N/A — benign controls as designated by source studies; histological subtypes not deposited"),
 ("RESULTS — Participants", "22", "Time interval and any clinical interventions between index test and reference standard", "N/A — expression and histology measured on the same specimen (paired design noted in Methods)"),
 ("RESULTS — Test results", "23", "Cross tabulation of the index test results (or their distribution) by the results of the reference standard", "Table S22 (2×2 confusion matrices at the pre-specified threshold, Cambridge external and GSE69223 internal)"),
 ("RESULTS — Test results", "24", "Estimates of diagnostic accuracy and their precision (such as 95% confidence intervals)", "Results, \"A four-gene panel replicates...\": AUCs with 95% CIs, DeLong tests, q-values; Tables S12–S14, S20, S22; Fig. 6B, E"),
 ("RESULTS — Test results", "25", "Any adverse events from performing the index test or the reference standard", "N/A — in-silico analysis of archived tissue; no adverse events possible"),
 ("DISCUSSION", "26", "Study limitations, including sources of potential bias, statistical uncertainty, and generalisability", "Discussion, final paragraphs (retrospective cohorts, missing demographics, unmodelled pairing in GSE69223, absent equivocal-gland cases, rare-cell assignment, unconfirmed prognosis)"),
 ("DISCUSSION", "27", "Implications for practice, including the intended use and clinical role of the index test", "Discussion, diagnostic paragraphs (add-on/transcript-level benchmark; prospective testing in equivocal glands as next step)"),
 ("OTHER INFORMATION", "28", "Registration number and name of registry", "N/A — retrospective analysis of public data; not registered (noted here)"),
 ("OTHER INFORMATION", "29", "Where the full study protocol can be accessed", "Declarations, \"Data and code availability\" (public code repository with analysis scripts); analysis plan pre-specified in Methods"),
 ("OTHER INFORMATION", "30", "Sources of funding and other support; role of funders", "Declarations, \"Funding\" and Title page"),
]
add_table(stard)

doc.add_page_break()

# ================= TRIPOD+AI =================
H("Part 2 — TRIPOD+AI checklist (27 items)", 12)
P("The study develops (discovery cohorts) and evaluates (internal and external cohorts) a multivariable "
  "prediction model; D/E as defined by TRIPOD+AI apply accordingly.")
tripod = [
 ("TITLE", "1", "Identify the study as developing or evaluating the performance of a multivariable prediction model, the target population, and the outcome to be predicted", "Title (diagnostic panel; prostate cancer; tumour vs benign tissue)"),
 ("ABSTRACT", "2", "See TRIPOD+AI for Abstracts checklist", "Abstract (structured; design, cohorts, AUC, conclusions)"),
 ("INTRODUCTION — Background", "3a", "Explain the healthcare context (including whether diagnostic or prognostic) and rationale for developing or evaluating the prediction model, including references to existing models", "Background paragraphs 1–3 (diagnostic; AMACR IHC and PCA3 as existing markers [4, 23, 24])"),
 ("INTRODUCTION — Background", "3b", "Describe the target population and the intended purpose of the prediction model in the context of the care pathway, including its intended users", "Background paragraphs 1–2 (patients with equivocal gland foci; pathologists as intended users; add-on to histology)"),
 ("INTRODUCTION — Background", "3c", "Describe any known health inequalities between sociodemographic groups", "Discussion notes absent demographics in public cohorts; ethnicity-stratified analysis not possible (noted as limitation)"),
 ("INTRODUCTION — Objectives", "4", "Specify the study objectives, including whether the study describes the development or validation of a prediction model (or both)", "Background, final paragraph: development in discovery cohorts and validation in two internal and one external cohort"),
 ("METHODS — Data", "5a", "Describe the sources of data separately for the development and evaluation datasets, the rationale for using these data, and representativeness of the data", "Methods, \"Data sources and study design\": GSE46602 (development), GSE69223/GSE55945 (internal validation), GSE70770 Cambridge (external evaluation); representativeness discussed (Discussion)"),
 ("METHODS — Data", "5b", "Specify the dates of the collected participant data, including start and end of participant accrual; and, if applicable, end of follow-up", "As deposited in the source GEO series; original cohort descriptions in [18]; accrual dates not re-reported (public de-identified data)"),
 ("METHODS — Participants", "6a", "Specify key elements of the study setting including the number and location of centres", "Methods, \"Data sources and study design\"; Fig. S6 (multi-centre: discovery + two internal + Cambridge/Stockholm)"),
 ("METHODS — Participants", "6b", "Describe the eligibility criteria for study participants", "Methods, \"Data sources and study design\""),
 ("METHODS — Participants", "6c", "Give details of any treatments received, and how they were handled", "N/A — diagnostic endpoint; treatment not modelled (prognostic exploratory analysis uses BCR only)"),
 ("METHODS — Data preparation", "7", "Describe any data pre-processing and quality checking, including whether this was similar across relevant sociodemographic groups", "Methods, \"Bulk transcriptome...\" (RMA as deposited, probe mapping, highest-expression-probe collapse, quantile normalisation) and \"Single-cell...\" (QC thresholds, Fig. S1–S2); sociodemographic subgroup QC not possible (no demographics)"),
 ("METHODS — Outcome", "8a", "Clearly define the outcome that is being predicted and the time horizon, including how and when assessed", "Histopathological tumour vs benign designation (diagnostic); BCR-free survival time in months for the exploratory prognostic analysis (Methods)"),
 ("METHODS — Outcome", "8b", "If outcome assessment requires subjective interpretation, describe the qualifications of the outcome assessors", "Histopathological labels assigned by the source studies (pathological review; see [18])"),
 ("METHODS — Outcome", "8c", "Report any actions to blind assessment of the outcome to be predicted", "Labels used only as class variables in fully computational pipelines; no manual reading step"),
 ("METHODS — Predictors", "9a", "Describe the choice of initial predictors and any pre-selection of predictors before model building", "Methods, \"Bulk transcriptome...\" and \"Robustness...\": 704 DEGs → 76-gene consensus → four-gene panel (discovery-only re-selection, Table S19)"),
 ("METHODS — Predictors", "9b", "Clearly define all predictors, including how and when they were measured", "Methods: microarray expression of AMACR, PCA3, HOXC6, HPN; same specimen as reference standard"),
 ("METHODS — Predictors", "9c", "If predictor measurement requires subjective interpretation, describe the qualifications of the predictor assessors", "N/A — quantitative transcriptomic measurements"),
 ("METHODS — Sample size", "10", "Explain how the study size was arrived at, and justify that the study size was sufficient", "Fixed public cohort sizes (n = 50/30/21 internal; 199 external); permutation analysis (Table S21) and CIs reported; sample-size limitation acknowledged"),
 ("METHODS — Missing data", "11", "Describe how missing data were handled. Provide reasons for omitting any data", "Methods, \"Diagnostic modelling...\": missing labels/follow-up excluded; absent demographics cannot be imputed (noted)"),
 ("METHODS — Analytical methods", "12a", "Describe how the data were used in the analysis, including whether the data were partitioned", "Methods: panel frozen in discovery cohorts; internal validation cohorts and external Cambridge series untouched until evaluation; Fig. S6"),
 ("METHODS — Analytical methods", "12b", "Describe how predictors were handled in the analyses", "Methods: within-cohort z-scores (mean of four); housekeeping-normalised and percentile variants (Table S20)"),
 ("METHODS — Analytical methods", "12c", "Specify the type of model, rationale, all model-building steps, including any hyperparameter tuning, and method for internal validation", "Methods, \"Diagnostic modelling...\": fixed-weight zero-parameter model (primary); LASSO and logistic comparators with 10-fold CV specified; benchmark comparison (Table S20 context)"),
 ("METHODS — Analytical methods", "12d", "Describe if and how any heterogeneity in estimates across clusters was handled", "Multi-cohort design tests heterogeneity across cohorts/platforms; per-cohort performance reported (Fig. 6B); no clustering variable beyond cohort"),
 ("METHODS — Analytical methods", "12e", "Specify all measures and plots used to evaluate model performance", "AUC/DeLong, calibration (Hosmer–Lemeshow-type, loess Fig. S5), DCA (Fig. S3), confusion matrix (Table S22); rationale given in Methods"),
 ("METHODS — Analytical methods", "12f", "Describe any model updating arising from the model evaluation", "None — model was not updated after evaluation (stated here)"),
 ("METHODS — Analytical methods", "12g", "For model evaluation, describe how the model predictions were calculated", "Methods + Code availability: score = mean of four within-cohort z-scores; single-sample formulae in Table S20; full scripts in public repository"),
 ("METHODS — Class imbalance", "13", "If class imbalance methods were used, state why and how", "None used; class ratios as deposited (36/14, 15/15, 13/8, 125/74)"),
 ("METHODS — Fairness", "14", "Describe any approaches that were used to address model fairness and their rationale", "Public cohorts lack sociodemographic variables; fairness analysis not possible (noted as limitation, Discussion)"),
 ("METHODS — Model output", "15", "Specify the output of the prediction model and details of any classification and thresholds", "Continuous score; pre-specified classification threshold score > 0 (zero-parameter); no optimised thresholds; Table S22"),
 ("METHODS — Training versus evaluation", "16", "Identify any differences between the development and evaluation data in healthcare setting, eligibility criteria, outcome, and predictors", "Methods + Fig. S6: platform change (Affymetrix → Illumina HumanHT-12), fresh-frozen vs FFPE, different patient populations; same four predictors and binary outcome"),
 ("METHODS — Ethical approval", "17", "Name the institutional research board or ethics committee that approved the study", "Declarations, \"Ethics statement\": secondary analysis of public de-identified data; source studies' approvals in [18]"),
 ("OPEN SCIENCE — Funding", "18a", "Give the source of funding and the role of the funders", "Declarations, \"Funding\""),
 ("OPEN SCIENCE — Conflicts of interest", "18b", "Declare any conflicts of interest and financial disclosures", "Declarations, \"Declaration of competing interest\" (none declared)"),
 ("OPEN SCIENCE — Protocol", "18c", "Indicate where the study protocol can be accessed or state that a protocol was not prepared", "No separate protocol document; pre-specified analysis rules in Methods (prognostic downgrade rule); analysis code in public repository"),
 ("OPEN SCIENCE — Registration", "18d", "Provide registration information, or state that the study was not registered", "Not registered — retrospective secondary analysis of public data (stated here)"),
 ("OPEN SCIENCE — Data sharing", "18e", "Provide details of the availability of the study data", "Declarations, \"Data and code availability\": all input series public (GSE accessions listed)"),
 ("OPEN SCIENCE — Code sharing", "18f", "Provide details of the availability of the analytical code", "Declarations, \"Data and code availability\": full analysis scripts in public repository (versioned release)"),
 ("PATIENT & PUBLIC INVOLVEMENT", "19", "Provide details of any patient and public involvement, or state no involvement", "None (stated here)"),
 ("RESULTS — Participants", "20a", "Describe the flow of participants through the study, including the number of participants with and without the outcome", "Fig. S6 (flow diagram); cohort counts in Methods and Fig. 6A; Table S22"),
 ("RESULTS — Participants", "20b", "Report the characteristics overall and for each data source", "Methods cohort descriptions; Table S15 (Stockholm PSA/Gleason); demographics not deposited in public series (noted)"),
 ("RESULTS — Participants", "20c", "For model evaluation, show a comparison with the development data of the distribution of important predictors", "Fig. 6C (log2 fold changes across cohorts); Fig. 6B (per-cohort score distributions underlying ROC); platform differences discussed"),
 ("RESULTS — Model development", "21", "Specify the number of participants and outcome events in each analysis", "Methods and Results: n = 50 (36 tumours), 30 (15 pairs), 21 (13/8), 199 (125/74); BCR 22 events (discovery), 45 events (Stockholm)"),
 ("RESULTS — Model specification", "22", "Provide details of the full prediction model to allow predictions in new individuals", "Methods + Table S20: genes, weights (equal, 0.25 each on z-scores), single-sample formulae; code publicly available"),
 ("RESULTS — Model performance", "23a", "Report model performance estimates with confidence intervals", "Results: AUCs with 95% CIs (Fig. 6B, E; Tables S12–S14, S20), calibration (Fig. S3, S5), DCA, confusion matrix (Table S22)"),
 ("RESULTS — Model performance", "23b", "If examined, report results of any heterogeneity in model performance across clusters", "Per-cohort performance reported (Fig. 6B); cross-platform transfer analysed (Cambridge); no intra-cohort clustering"),
 ("RESULTS — Model updating", "24", "Report the results from any model updating", "None performed (stated here)"),
 ("DISCUSSION — Interpretation", "25", "Give an overall interpretation of the main results, including issues of fairness", "Discussion (interpretation in context of AMACR/PCA3; fairness not assessable — noted)"),
 ("DISCUSSION — Limitations", "26", "Discuss any limitations of the study", "Discussion, final paragraphs (comprehensive list)"),
 ("DISCUSSION — Usability", "27a", "Describe how poor quality or unavailable input data should be assessed and handled when implementing the model", "Discussion (single-sample deployment requires expression of four genes; housekeeping reference disclosed as assumed, Table S20)"),
 ("DISCUSSION — Usability", "27b", "Specify whether users will be required to interact in the handling of input data or use of the model", "Discussion: prospective tissue test format; pathologist workflow discussed; no user interaction beyond standard laboratory processing"),
 ("DISCUSSION — Usability", "27c", "Discuss any next steps for future research, with a view to applicability and generalizability", "Discussion final paragraphs: prospective testing in equivocal glands; organoid/xenograft perturbation of the core; protein-level compartment confirmation"),
]
add_table(tripod)

P("")
P("Note: 'N/A' marks items that are not applicable to this retrospective, fully computational study of "
  "publicly deposited, de-identified data; the reason is given in place of a page reference. All supplementary "
  "tables (S1–S22) and figures (S1–S6) are provided with the submission.", 9)

doc.save(OUT)
print("saved:", OUT, os.path.getsize(OUT), "bytes")
