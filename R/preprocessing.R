########################################
## Preprocessing
########################################
preprocessing = function(input_path, output_dir, python_path = NULL) {
  for (pkg in c("openxlsx", "dplyr", "reticulate")) if (!requireNamespace(pkg, quietly = TRUE)) stop("Required R package is missing: ", pkg)
  if (missing(input_path) || !file.exists(input_path)) stop("Input path not found: ", input_path)
  if (missing(output_dir) || !nzchar(output_dir)) stop("Specify an output directory.")
  dir_output = output_dir
  library(reticulate)
  if (!is.null(python_path)) {
    if (!file.exists(python_path)) stop("Python executable not found: ", python_path)
    reticulate::use_python(python_path, required = TRUE)
  }
  message("[1/6] Reading input data...")
  integration_excluded = list()
  if (!dir.exists(input_path) && grepl("\\.(rdata|rda)$", input_path, ignore.case = TRUE)) {
    env = new.env(parent = emptyenv()); loaded = load(input_path, envir = env)
    if (!"el" %in% loaded || !is.list(env$el) || !length(env$el)) stop("Rdata does not contain a valid el list.")
    el = env$el
    if ("integration_excluded" %in% loaded) integration_excluded = env$integration_excluded
    if ("smiles_raw_by_endpoint" %in% loaded) for (endpoint in names(el)) {
      raw = env$smiles_raw_by_endpoint[[endpoint]]
      if (is.null(raw) || length(raw) != nrow(el[[endpoint]])) stop("SMILES row count mismatch: ", endpoint)
      el[[endpoint]]$SMILES = raw
    }
  } else {
    paths = if (dir.exists(input_path)) list.files(input_path, pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE) else input_path
    paths = paths[!grepl("^~\\$", basename(paths))]
    if (!length(paths) || any(!grepl("\\.xlsx$", paths, ignore.case = TRUE))) stop("Specify an xlsx file or a directory containing xlsx files.")
    pieces = list()
    for (path in paths) {
      message("  Reading: ", basename(path))
      df = openxlsx::read.xlsx(path, check.names = FALSE, sep.names = " ", skipEmptyCols = FALSE)
      names(df) = trimws(sub("^\ufeff", "", names(df)))
      if (anyDuplicated(names(df))) stop("Duplicate column names: ", path)
      required = c("Test", "Test_Type", "Test_Subject", "Measurement_Relation", "SMILES_Structure_Parent", "SMILES_Salt")
      absent = setdiff(required, names(df))
      if (length(absent)) stop("Missing required columns (", basename(path), "): ", paste(absent, collapse = ", "))
      df[] = lapply(df, as.character)
      if (any(is.na(df$Test_Type) | !nzchar(trimws(df$Test_Type)))) stop("Test_Type is missing: ", path)
      for (endpoint in unique(trimws(df$Test_Type))) {
        part = df[trimws(df$Test_Type) == endpoint, , drop = FALSE]
        pieces[[endpoint]] = c(pieces[[endpoint]], list(part))
      }
    }
    el = lapply(pieces, dplyr::bind_rows)
    if (!length(el)) stop("No input rows found.")
    for (endpoint in names(el)) {
      df = el[[endpoint]]
      if (any(!(trimws(df$Measurement_Relation) %in% "="))) stop(endpoint, ": Measurement_Relation must be '='.")
      if (any(!(trimws(df$Test_Subject) %in% c("Human", "Rat", "Mouse", "-")))) stop(endpoint, ": Check Test_Subject.")
    }
  }
is_missing = function(x) is.na(x) | toupper(trimws(as.character(x))) %in% c("", "NA", "N/A", "NULL", "-")
message("[2/6] Preparing RDKit SMILES processing...")
py_run_string(r"(
from functools import lru_cache
from rdkit import Chem, rdBase, RDLogger
# RDKit diagnostics are recorded as status/issue; avoid repetitive console errors.
RDLogger.DisableLog("rdApp.error")
RDLogger.DisableLog("rdApp.warning")
# Tautomer canonicalization is optional and NOT needed to train the primary model.
ENABLE_TAUTOMER_AUDIT = False
from rdkit.Chem.MolStandardize import rdMolStandardize

counterions_raw = {
    '[Cl-]', 'Cl', '[Br-]', 'Br', '[I-]', 'I', '[F-]', 'F',
    '[Na+]', '[K+]', '[Li+]', '[Ca+2]', '[Mg+2]', '[NH4+]',
    'O=S(=O)(O)O', 'O=S(=O)(O)[O-]', 'O=S(=O)([O-])[O-]',
    'O=P(O)(O)O', 'O=P([O-])(O)O', 'O=P([O-])([O-])O',
    'CS(=O)(=O)O', 'CS(=O)(=O)[O-]',
    'O=C(O)C(F)(F)F', 'O=C([O-])C(F)(F)F'
}

def canonical_key(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        raise ValueError('Invalid counterion: ' + s)
    return Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)

counterions = {canonical_key(s) for s in counterions_raw}
water_key = canonical_key('O')
parser = Chem.SmilesParserParams()
parser.parseName = False
parser.allowCXSMILES = False
normalizer = rdMolStandardize.Normalizer()
uncharger = rdMolStandardize.Uncharger()
tautomerizer = rdMolStandardize.TautomerEnumerator()

@lru_cache(maxsize=150000)
def inspect_structure(value):
    # Return (kind, parent_smiles, model_smiles, tautomer_key, removal_type).
    value = (value or '').strip()
    if not value:
        return ('missing', '', '', '', '')
    try:
        mol = Chem.MolFromSmiles(value, parser)
        if mol is None or mol.GetNumAtoms() == 0:
            return ('invalid', '', '', '', '')
        if any(a.GetAtomicNum() == 0 or a.GetAtomMapNum() != 0 for a in mol.GetAtoms()):
            return ('query_or_mapped_structure', '', '', '', '')
        pieces = Chem.GetMolFrags(mol, asMols=True)
        kind, removal = 'parent', ''
        if len(pieces) > 1:
            keys = [Chem.MolToSmiles(p, canonical=True, isomericSmiles=True) for p in pieces]
            removed = [k for k in keys if k in counterions or k == water_key]
            candidates = [p for p, k in zip(pieces, keys) if k not in counterions and k != water_key]
            if len(candidates) != 1 or len(removed) == 0:
                return ('unresolved_fragments', '', '', '', '')
            mol = candidates[0]
            has_counterion = any(k in counterions for k in keys)
            removal = 'salt_and_or_hydrate' if has_counterion and water_key in keys else ('salt' if has_counterion else 'hydrate')
            kind = removal
        if not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
            return ('noncarbon_structure', '', '', '', '')
        parent_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        model = normalizer.normalize(Chem.Mol(mol))
        if Chem.GetFormalCharge(model) != 0:
            model = uncharger.uncharge(model)
        Chem.SanitizeMol(model)
        # Use a consistent stereo-free structure for grouping and model input.
        Chem.RemoveStereochemistry(model)
        model_smiles = Chem.MolToSmiles(model, canonical=True, isomericSmiles=True)
        # Optional audit MUST NOT cause a valid model SMILES to be rejected.
        taut_smiles = ""
        if ENABLE_TAUTOMER_AUDIT:
            try:
                taut = tautomerizer.Canonicalize(Chem.Mol(model))
                Chem.SanitizeMol(taut)
                taut_smiles = Chem.MolToSmiles(taut, canonical=True, isomericSmiles=True)
            except (ValueError, RuntimeError, OverflowError):
                pass
        return (kind, parent_smiles, model_smiles, taut_smiles, removal)
    except (ValueError, RuntimeError, OverflowError):
        return ('standardization_failed', '', '', '', '')

def preprocess_structures(raw_values, parents, salts):
    cols = ('original', 'parent', 'salt', 'model', 'tautomer', 'kind', 'issue', 'status', 'fragment_removal')
    output = {k: [] for k in cols}
    if not (len(raw_values) == len(parents) == len(salts)):
        raise ValueError('SMILES column lengths differ')
    valid_kinds = {'parent', 'salt', 'hydrate', 'salt_and_or_hydrate'}
    for raw, parent, salt in zip(raw_values, parents, salts):
        raw = (raw or '').strip()
        parent = (parent or '').strip()
        salt = (salt or '').strip()
        # Distinguish original source representation from standardization outputs.
        original = raw if raw else (salt if salt else parent)
        issues = []
        raw_info = inspect_structure(raw) if raw else None
        p_info = inspect_structure(parent) if parent else None
        s_info = inspect_structure(salt) if salt else None
        if raw_info is not None:
            if raw_info[0] not in valid_kinds:
                issues.append('raw_' + raw_info[0])
            elif raw_info[0] == 'parent':
                if not parent:
                    parent = raw
                    p_info = raw_info
                elif p_info is not None and p_info[2] != raw_info[2]:
                    issues.append('raw_parent_conflict')
            else:
                if not salt:
                    salt = raw
                    s_info = raw_info
                elif s_info is not None and s_info[2] != raw_info[2]:
                    issues.append('raw_salt_conflict')
        if s_info is not None and s_info[0] not in {'salt', 'hydrate', 'salt_and_or_hydrate'}:
            issues.append('salt_' + s_info[0])
        if p_info is not None and p_info[0] != 'parent':
            issues.append('parent_' + p_info[0])
        if not parent and s_info is not None and s_info[0] in {'salt', 'hydrate', 'salt_and_or_hydrate'}:
            parent = s_info[1]  # Salt-derived parent retains its protonation.
            p_info = inspect_structure(parent)
        if p_info is None:
            issues.append('parent_missing')
        elif p_info[0] != 'parent':
            if 'parent_' + p_info[0] not in issues:
                issues.append('parent_' + p_info[0])
        # Compare canonical model structures: acid and its sodium salt can agree.
        if p_info is not None and s_info is not None and p_info[2] and s_info[2] and p_info[2] != s_info[2]:
            issues.append('parent_salt_conflict')
        if raw_info is not None and raw_info[0] in valid_kinds and p_info is not None and p_info[2] and raw_info[2] != p_info[2]:
            issues.append('raw_final_parent_conflict')
        issues = list(dict.fromkeys(issues))
        model = p_info[2] if p_info is not None and p_info[0] == 'parent' else ''
        taut = p_info[3] if model else ''
        # Any conflict or invalid supplied form needs manual review; no silent resolution.
        status = 'accepted' if model and not issues else ('review' if issues else 'excluded')
        kind = (raw_info or s_info or p_info or ('missing',))[0]
        removal = s_info[4] if s_info is not None else ((raw_info[4] if raw_info is not None else ''))
        vals = (original, parent, salt, model, taut, kind, '|'.join(issues), status, removal)
        for k, v in zip(cols, vals):
            output[k].append(v)
    return output
)")
message("RDKit version: ", py$rdBase$rdkitVersion)
message("[3/6] Standardizing SMILES...")
processed = lapply(names(el), function(endpoint) {
  message("  Standardizing: ", endpoint, " (", nrow(el[[endpoint]]), " rows)")
  df = el[[endpoint]]
  if (!is.data.frame(df) || anyDuplicated(names(df))) stop("Check the input data and column names.")
  for (nm in c("Chemical ID", "Chemical Name", "Source Database", "Reference", "SMILES_Structure_Parent", "SMILES_Salt", "Test_Subject", "Measurement_Class", "Measurement_Unit")) if (!nm %in% names(df)) df[[nm]] = rep(NA_character_, nrow(df))
  get_col = function(nm) if (nm %in% names(df)) as.character(df[[nm]]) else rep(NA_character_, nrow(df))
  clean = function(x) {x = trimws(as.character(x)); x[is_missing(x)] = ""; x}
  rawcol = names(df)[tolower(names(df)) == "smiles"]
  if (length(rawcol) > 1L) stop("Multiple SMILES columns found.")
  df$SMILES_Input_Raw = if (length(rawcol)) get_col(rawcol) else rep(NA_character_, nrow(df))
  df$SMILES_Input_Parent = get_col("SMILES_Structure_Parent")
  df$SMILES_Input_Salt = get_col("SMILES_Salt")
  output_columns = c(SMILES_Original = "original", SMILES_Structure_Parent = "parent", SMILES_Salt = "salt", SMILES_Standardized = "model", SMILES_TautomerCanonical = "tautomer", SMILES_Input_Class = "kind", SMILES_Fragment_Removal = "fragment_removal", SMILES_Issue = "issue", SMILES_Status = "status")
  if (!nrow(df)) { for (nm in names(output_columns)) df[[nm]] = character(); return(df) }
  res = py$preprocess_structures(as.list(clean(df$SMILES_Input_Raw)), as.list(clean(df$SMILES_Input_Parent)), as.list(clean(df$SMILES_Input_Salt)))
  for (nm in names(output_columns)) {x = as.character(unlist(res[[output_columns[[nm]]]], use.names = FALSE)); if (length(x) != nrow(df)) stop("SMILES processing returned an incorrect row count."); x[x == ""] = NA_character_; df[[nm]] = x}
  df
})
names(processed) = names(el)
accepted = lapply(processed, function(df) df$SMILES_Status %in% "accepted" & !is_missing(df$SMILES_Standardized))
unique_smiles = sort(unique(unlist(Map(function(df, ok) as.character(df$SMILES_Standardized[ok]), processed, accepted), use.names = FALSE)))
if (!length(unique_smiles)) stop("No accepted SMILES. Check the input and RDKit environment.")
id_map = setNames(paste0("melloddy", seq_along(unique_smiles)), unique_smiles)
for (endpoint in names(processed)) {df = processed[[endpoint]]; ok = accepted[[endpoint]]; df$`Chemical ID`[ok] = unname(id_map[df$SMILES_Standardized[ok]]); processed[[endpoint]] = df}
name_data = do.call(rbind, lapply(processed, function(df) df[df$SMILES_Status %in% "accepted" & !is_missing(df$SMILES_Standardized) & !is_missing(df$`Chemical Name`), c("SMILES_Standardized", "Chemical Name"), drop = FALSE]))
name_map = character()
if (nrow(name_data)) {
  name_data$`Chemical Name` = trimws(name_data$`Chemical Name`)
  name_map = vapply(split(name_data$`Chemical Name`, name_data$SMILES_Standardized), function(x) {f = table(x); sort(names(f)[f == max(f)])[1]}, character(1))
}
merge_values = function(x) {
  x = trimws(as.character(x)); x = x[!is_missing(x)]
  if (!length(x)) return(NA_character_)
  vals = unlist(lapply(x, function(y) {
    if (grepl("^(\\[[^][]+\\])+$", y, perl = TRUE)) {
      m = gregexpr("\\[([^][]+)\\]", y, perl = TRUE); substring(regmatches(y, m)[[1]], 2L, nchar(regmatches(y, m)[[1]]) - 1L)
    } else y
  }), use.names = FALSE)
  vals = sort(unique(trimws(vals[!is_missing(vals)])))
  if (!length(vals)) return(NA_character_)
  if (length(vals) == 1L) return(vals)
  paste0("[", vals, "]", collapse = "")
}
safe_file = function(x) {y = gsub('[<>:"/\\\\|?*]', "_", x); y = sub("[. ]+$", "", y); if (!nzchar(y)) stop("Invalid output filename"); y}
filtered = list(); final = list(); excluded = integration_excluded
message("[4/6] Filtering and aggregating endpoints...")
for (endpoint in names(processed)) {
  message("  Processing: ", endpoint)
  df = processed[[endpoint]]
  value_col = if (endpoint %in% c("Caco-2", "SPIP", "Intestinal Effective Permeability")) "Measurement_Value_AtoB" else "Measurement_Value"
  if (!value_col %in% names(df)) stop(endpoint, ": missing measurement value column: ", value_col)
  raw = as.character(df[[value_col]]); val = suppressWarnings(as.numeric(trimws(raw)))
  # Peff: convert the actual value before filtering and averaging.
  peff_unit_factor = NULL
  if (endpoint %in% c("SPIP", "Intestinal Effective Permeability")) {
    u = tolower(trimws(as.character(df$Measurement_Unit)))
    u = gsub("[[:space:]]", "", u)
    u = gsub("−|–", "-", u)
    u = gsub("⁻⁶", "-6", u, fixed = TRUE)
    u = gsub("⁻⁴", "-4", u, fixed = TRUE)
    u = gsub("\\^", "", u)
    factor_map = c("10-6cm/s" = 1, "1e-6cm/s" = 1, "10(-6)cm/s" = 1,
                   "10-4cm/s" = 100, "1e-4cm/s" = 100, "10(-4)cm/s" = 100,
                   "10-5cm/s" = 10, "1e-5cm/s" = 10, "cm/s" = 1e6,
                   "cm/sec" = 1e6, "10-6cm/sec" = 1, "nm/s" = 0.1, "um/s" = 100,
                   "µm/s" = 100, "μm/s" = 100, "m/s" = 1e8, "cm/min" = 1e6/60,
                   "10-3cm/min" = 1000/60)
    peff_unit_factor = unname(factor_map[u])
  }
  reason = rep(NA_character_, nrow(df))
  fail_smiles = !(df$SMILES_Status %in% "accepted") | is_missing(df$SMILES_Standardized)
  reason[fail_smiles] = ifelse(is_missing(df$SMILES_Issue[fail_smiles]), "invalid_SMILES", paste0("SMILES: ", df$SMILES_Issue[fail_smiles]))
  put = function(reason, mask, label) {take = is.na(reason) & !is.na(mask) & mask; reason[take] = label; reason}
  reason = put(reason, is_missing(raw), "missing_value")
  reason = put(reason, !is.finite(val) & grepl("[", raw, fixed = TRUE), if (endpoint == "pKa") "pKa_multiple_value" else "multiple_value_not_used")
  reason = put(reason, !is.finite(val), "nonnumeric_or_nonfinite_value")
  if (!is.null(peff_unit_factor)) reason = put(reason, is.na(peff_unit_factor), "Peff_missing_or_unrecognized_unit")
  if (endpoint == "logP") reason = put(reason, is.finite(val) & val > 10, "logP_above_10")
  if (endpoint == "PPB") {reason = put(reason, is.finite(val) & val > 100, "PPB_above_100"); reason = put(reason, is.finite(val) & val < 0, "PPB_below_0")}
  if (endpoint %in% c("pKa", "logP")) reason = put(reason, !(trimws(as.character(df$Measurement_Class)) %in% c("실험데이터", "Experimental", "experimental")), paste0(endpoint, "_not_experimental"))
  if (any(!is.na(reason))) {rej = df[!is.na(reason), , drop = FALSE]; rej$Reason = reason[!is.na(reason)]; excluded[[paste0("preprocessing_", endpoint)]] = rej}
  keep = is.na(reason)
  df = df[keep, , drop = FALSE]
  if (!is.null(peff_unit_factor)) {
    val = val * peff_unit_factor / 100
    df$Measurement_Unit = rep("10-4 cm/s", nrow(df))
  }
  df[[value_col]] = val[keep]
  filtered[[endpoint]] = df
  group = interaction(df$Test_Subject, df$SMILES_Standardized, drop = TRUE, lex.order = TRUE)
  parts = split(seq_len(nrow(df)), group, drop = TRUE)
  numeric_cols = intersect(c("Measurement_Value", "Measurement_Value_AtoB", "Measurement_Value_BtoA", "Measurement_Value_acidic", "Measurement_Value_basic"), names(df))
  rows = lapply(parts, function(idx) {
    block = df[idx, , drop = FALSE]
    out = lapply(block, merge_values)
    out[["Test_Subject"]] = as.character(block$Test_Subject[1])
    for (nm in numeric_cols) {
      x = trimws(as.character(block[[nm]])); x = x[!is_missing(x)]
      nums = suppressWarnings(as.numeric(x))
      if (length(x) && all(is.finite(nums))) out[[nm]] = as.character(round(mean(nums), if (endpoint %in% c("SPIP", "Intestinal Effective Permeability")) 4 else 2))
    }
    out[["Chemical Name"]] = unname(name_map[block$SMILES_Standardized[1]])
    if (!length(out[["Chemical Name"]]) || is.na(out[["Chemical Name"]])) out[["Chemical Name"]] = NA_character_
    if (endpoint == "PPB") {
      out[[value_col]] = as.character(round(mean(as.numeric(block[[value_col]])) / 100, 4))
      out[["Measurement_Unit"]] = "fraction"
    }
    as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  })
  if (length(rows)) final[[endpoint]] = dplyr::bind_rows(rows) else {
    final[[endpoint]] = df[FALSE, , drop = FALSE]
  }
}
message("Calculating molecular weights...")
py_run_string("from rdkit.Chem import Descriptors\ndef calculate_mw(smiles):\n    return [Descriptors.MolWt(Chem.MolFromSmiles(s)) for s in smiles]")
mw_values = as.numeric(unlist(py$calculate_mw(as.list(unique_smiles)), use.names = FALSE))
if (length(mw_values) != length(unique_smiles) || any(!is.finite(mw_values))) stop("Molecular weight calculation failed.")
mw = data.frame(`Chemical ID` = unname(id_map[unique_smiles]), `Chemical Name` = unname(name_map[unique_smiles]), SMILES_Standardized = unique_smiles, Test = "Physicochem", Test_Type = "MW", Test_Subject = "-", Measurement_Type = "MW", Measurement_Relation = "=", Measurement_Value = round(mw_values, 2), Measurement_Unit = "g/mol", `Source Database` = "Calculated in-house", Reference = "RDKit Descriptors.MolWt", check.names = FALSE, stringsAsFactors = FALSE)
filtered[["MW"]] = mw; final[["MW"]] = mw
# Human Peff from Caco-2 supplements compounds without a measured SPIP value.
peff_endpoint = "Intestinal Effective Permeability"
peff_existing = filtered[[peff_endpoint]]
spip_smiles = character()
for (nm in intersect(c(peff_endpoint, "SPIP"), names(filtered))) {
  candidate = filtered[[nm]]
  assay = if ("Assay" %in% names(candidate)) as.character(candidate$Assay) else rep("", nrow(candidate))
  source = if ("Source Database" %in% names(candidate)) as.character(candidate########################################
## Preprocessing
########################################
preprocessing = function(input_path, output_dir, python_path = NULL) {
  for (pkg in c("openxlsx", "dplyr", "reticulate")) if (!requireNamespace(pkg, quietly = TRUE)) stop("Required R package is missing: ", pkg)
  if (missing(input_path) || !file.exists(input_path)) stop("Input path not found: ", input_path)
  if (missing(output_dir) || !nzchar(output_dir)) stop("Specify an output directory.")
  dir_output = output_dir
  library(reticulate)
  if (!is.null(python_path)) {
    if (!file.exists(python_path)) stop("Python executable not found: ", python_path)
    reticulate::use_python(python_path, required = TRUE)
  }
  message("[1/6] Reading input data...")
  integration_excluded = list()
  if (!dir.exists(input_path) && grepl("\\.(rdata|rda)$", input_path, ignore.case = TRUE)) {
    env = new.env(parent = emptyenv()); loaded = load(input_path, envir = env)
    if (!"el" %in% loaded || !is.list(env$el) || !length(env$el)) stop("Rdata does not contain a valid el list.")
    el = env$el
    if ("integration_excluded" %in% loaded) integration_excluded = env$integration_excluded
    if ("smiles_raw_by_endpoint" %in% loaded) for (endpoint in names(el)) {
      raw = env$smiles_raw_by_endpoint[[endpoint]]
      if (is.null(raw) || length(raw) != nrow(el[[endpoint]])) stop("SMILES row count mismatch: ", endpoint)
      el[[endpoint]]$SMILES = raw
    }
  } else {
    paths = if (dir.exists(input_path)) list.files(input_path, pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE) else input_path
    paths = paths[!grepl("^~\\$", basename(paths))]
    if (!length(paths) || any(!grepl("\\.xlsx$", paths, ignore.case = TRUE))) stop("Specify an xlsx file or a directory containing xlsx files.")
    pieces = list()
    for (path in paths) {
      message("  Reading: ", basename(path))
      df = openxlsx::read.xlsx(path, check.names = FALSE, sep.names = " ", skipEmptyCols = FALSE)
      names(df) = trimws(sub("^\ufeff", "", names(df)))
      if (anyDuplicated(names(df))) stop("Duplicate column names: ", path)
      required = c("Test", "Test_Type", "Test_Subject", "Measurement_Relation", "SMILES_Structure_Parent", "SMILES_Salt")
      absent = setdiff(required, names(df))
      if (length(absent)) stop("Missing required columns (", basename(path), "): ", paste(absent, collapse = ", "))
      df[] = lapply(df, as.character)
      if (any(is.na(df$Test_Type) | !nzchar(trimws(df$Test_Type)))) stop("Test_Type is missing: ", path)
      for (endpoint in unique(trimws(df$Test_Type))) {
        part = df[trimws(df$Test_Type) == endpoint, , drop = FALSE]
        pieces[[endpoint]] = c(pieces[[endpoint]], list(part))
      }
    }
    el = lapply(pieces, dplyr::bind_rows)
    if (!length(el)) stop("No input rows found.")
    for (endpoint in names(el)) {
      df = el[[endpoint]]
      if (any(!(trimws(df$Measurement_Relation) %in% "="))) stop(endpoint, ": Measurement_Relation must be '='.")
      if (any(!(trimws(df$Test_Subject) %in% c("Human", "Rat", "Mouse", "-")))) stop(endpoint, ": Check Test_Subject.")
    }
  }
is_missing = function(x) is.na(x) | toupper(trimws(as.character(x))) %in% c("", "NA", "N/A", "NULL", "-")
message("[2/6] Preparing RDKit SMILES processing...")
py_run_string(r"(
from functools import lru_cache
from rdkit import Chem, rdBase, RDLogger
# RDKit diagnostics are recorded as status/issue; avoid repetitive console errors.
RDLogger.DisableLog("rdApp.error")
RDLogger.DisableLog("rdApp.warning")
# Tautomer canonicalization is optional and NOT needed to train the primary model.
ENABLE_TAUTOMER_AUDIT = False
from rdkit.Chem.MolStandardize import rdMolStandardize

counterions_raw = {
    '[Cl-]', 'Cl', '[Br-]', 'Br', '[I-]', 'I', '[F-]', 'F',
    '[Na+]', '[K+]', '[Li+]', '[Ca+2]', '[Mg+2]', '[NH4+]',
    'O=S(=O)(O)O', 'O=S(=O)(O)[O-]', 'O=S(=O)([O-])[O-]',
    'O=P(O)(O)O', 'O=P([O-])(O)O', 'O=P([O-])([O-])O',
    'CS(=O)(=O)O', 'CS(=O)(=O)[O-]',
    'O=C(O)C(F)(F)F', 'O=C([O-])C(F)(F)F'
}

def canonical_key(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        raise ValueError('Invalid counterion: ' + s)
    return Chem.MolToSmiles(m, canonical=True, isomericSmiles=True)

counterions = {canonical_key(s) for s in counterions_raw}
water_key = canonical_key('O')
parser = Chem.SmilesParserParams()
parser.parseName = False
parser.allowCXSMILES = False
normalizer = rdMolStandardize.Normalizer()
uncharger = rdMolStandardize.Uncharger()
tautomerizer = rdMolStandardize.TautomerEnumerator()

@lru_cache(maxsize=150000)
def inspect_structure(value):
    # Return (kind, parent_smiles, model_smiles, tautomer_key, removal_type).
    value = (value or '').strip()
    if not value:
        return ('missing', '', '', '', '')
    try:
        mol = Chem.MolFromSmiles(value, parser)
        if mol is None or mol.GetNumAtoms() == 0:
            return ('invalid', '', '', '', '')
        if any(a.GetAtomicNum() == 0 or a.GetAtomMapNum() != 0 for a in mol.GetAtoms()):
            return ('query_or_mapped_structure', '', '', '', '')
        pieces = Chem.GetMolFrags(mol, asMols=True)
        kind, removal = 'parent', ''
        if len(pieces) > 1:
            keys = [Chem.MolToSmiles(p, canonical=True, isomericSmiles=True) for p in pieces]
            removed = [k for k in keys if k in counterions or k == water_key]
            candidates = [p for p, k in zip(pieces, keys) if k not in counterions and k != water_key]
            if len(candidates) != 1 or len(removed) == 0:
                return ('unresolved_fragments', '', '', '', '')
            mol = candidates[0]
            has_counterion = any(k in counterions for k in keys)
            removal = 'salt_and_or_hydrate' if has_counterion and water_key in keys else ('salt' if has_counterion else 'hydrate')
            kind = removal
        if not any(a.GetAtomicNum() == 6 for a in mol.GetAtoms()):
            return ('noncarbon_structure', '', '', '', '')
        parent_smiles = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        model = normalizer.normalize(Chem.Mol(mol))
        if Chem.GetFormalCharge(model) != 0:
            model = uncharger.uncharge(model)
        Chem.SanitizeMol(model)
        # Use a consistent stereo-free structure for grouping and model input.
        Chem.RemoveStereochemistry(model)
        model_smiles = Chem.MolToSmiles(model, canonical=True, isomericSmiles=True)
        # Optional audit MUST NOT cause a valid model SMILES to be rejected.
        taut_smiles = ""
        if ENABLE_TAUTOMER_AUDIT:
            try:
                taut = tautomerizer.Canonicalize(Chem.Mol(model))
                Chem.SanitizeMol(taut)
                taut_smiles = Chem.MolToSmiles(taut, canonical=True, isomericSmiles=True)
            except (ValueError, RuntimeError, OverflowError):
                pass
        return (kind, parent_smiles, model_smiles, taut_smiles, removal)
    except (ValueError, RuntimeError, OverflowError):
        return ('standardization_failed', '', '', '', '')

def preprocess_structures(raw_values, parents, salts):
    cols = ('original', 'parent', 'salt', 'model', 'tautomer', 'kind', 'issue', 'status', 'fragment_removal')
    output = {k: [] for k in cols}
    if not (len(raw_values) == len(parents) == len(salts)):
        raise ValueError('SMILES column lengths differ')
    valid_kinds = {'parent', 'salt', 'hydrate', 'salt_and_or_hydrate'}
    for raw, parent, salt in zip(raw_values, parents, salts):
        raw = (raw or '').strip()
        parent = (parent or '').strip()
        salt = (salt or '').strip()
        # Distinguish original source representation from standardization outputs.
        original = raw if raw else (salt if salt else parent)
        issues = []
        raw_info = inspect_structure(raw) if raw else None
        p_info = inspect_structure(parent) if parent else None
        s_info = inspect_structure(salt) if salt else None
        if raw_info is not None:
            if raw_info[0] not in valid_kinds:
                issues.append('raw_' + raw_info[0])
            elif raw_info[0] == 'parent':
                if not parent:
                    parent = raw
                    p_info = raw_info
                elif p_info is not None and p_info[2] != raw_info[2]:
                    issues.append('raw_parent_conflict')
            else:
                if not salt:
                    salt = raw
                    s_info = raw_info
                elif s_info is not None and s_info[2] != raw_info[2]:
                    issues.append('raw_salt_conflict')
        if s_info is not None and s_info[0] not in {'salt', 'hydrate', 'salt_and_or_hydrate'}:
            issues.append('salt_' + s_info[0])
        if p_info is not None and p_info[0] != 'parent':
            issues.append('parent_' + p_info[0])
        if not parent and s_info is not None and s_info[0] in {'salt', 'hydrate', 'salt_and_or_hydrate'}:
            parent = s_info[1]  # Salt-derived parent retains its protonation.
            p_info = inspect_structure(parent)
        if p_info is None:
            issues.append('parent_missing')
        elif p_info[0] != 'parent':
            if 'parent_' + p_info[0] not in issues:
                issues.append('parent_' + p_info[0])
        # Compare canonical model structures: acid and its sodium salt can agree.
        if p_info is not None and s_info is not None and p_info[2] and s_info[2] and p_info[2] != s_info[2]:
            issues.append('parent_salt_conflict')
        if raw_info is not None and raw_info[0] in valid_kinds and p_info is not None and p_info[2] and raw_info[2] != p_info[2]:
            issues.append('raw_final_parent_conflict')
        issues = list(dict.fromkeys(issues))
        model = p_info[2] if p_info is not None and p_info[0] == 'parent' else ''
        taut = p_info[3] if model else ''
        # Any conflict or invalid supplied form needs manual review; no silent resolution.
        status = 'accepted' if model and not issues else ('review' if issues else 'excluded')
        kind = (raw_info or s_info or p_info or ('missing',))[0]
        removal = s_info[4] if s_info is not None else ((raw_info[4] if raw_info is not None else ''))
        vals = (original, parent, salt, model, taut, kind, '|'.join(issues), status, removal)
        for k, v in zip(cols, vals):
            output[k].append(v)
    return output
)")
message("RDKit version: ", py$rdBase$rdkitVersion)
message("[3/6] Standardizing SMILES...")
processed = lapply(names(el), function(endpoint) {
  message("  Standardizing: ", endpoint, " (", nrow(el[[endpoint]]), " rows)")
  df = el[[endpoint]]
  if (!is.data.frame(df) || anyDuplicated(names(df))) stop("Check the input data and column names.")
  for (nm in c("Chemical ID", "Chemical Name", "Source Database", "Reference", "SMILES_Structure_Parent", "SMILES_Salt", "Test_Subject", "Measurement_Class", "Measurement_Unit")) if (!nm %in% names(df)) df[[nm]] = rep(NA_character_, nrow(df))
  get_col = function(nm) if (nm %in% names(df)) as.character(df[[nm]]) else rep(NA_character_, nrow(df))
  clean = function(x) {x = trimws(as.character(x)); x[is_missing(x)] = ""; x}
  rawcol = names(df)[tolower(names(df)) == "smiles"]
  if (length(rawcol) > 1L) stop("Multiple SMILES columns found.")
  df$SMILES_Input_Raw = if (length(rawcol)) get_col(rawcol) else rep(NA_character_, nrow(df))
  df$SMILES_Input_Parent = get_col("SMILES_Structure_Parent")
  df$SMILES_Input_Salt = get_col("SMILES_Salt")
  output_columns = c(SMILES_Original = "original", SMILES_Structure_Parent = "parent", SMILES_Salt = "salt", SMILES_Standardized = "model", SMILES_TautomerCanonical = "tautomer", SMILES_Input_Class = "kind", SMILES_Fragment_Removal = "fragment_removal", SMILES_Issue = "issue", SMILES_Status = "status")
  if (!nrow(df)) { for (nm in names(output_columns)) df[[nm]] = character(); return(df) }
  res = py$preprocess_structures(as.list(clean(df$SMILES_Input_Raw)), as.list(clean(df$SMILES_Input_Parent)), as.list(clean(df$SMILES_Input_Salt)))
  for (nm in names(output_columns)) {x = as.character(unlist(res[[output_columns[[nm]]]], use.names = FALSE)); if (length(x) != nrow(df)) stop("SMILES processing returned an incorrect row count."); x[x == ""] = NA_character_; df[[nm]] = x}
  df
})
names(processed) = names(el)
accepted = lapply(processed, function(df) df$SMILES_Status %in% "accepted" & !is_missing(df$SMILES_Standardized))
unique_smiles = sort(unique(unlist(Map(function(df, ok) as.character(df$SMILES_Standardized[ok]), processed, accepted), use.names = FALSE)))
if (!length(unique_smiles)) stop("No accepted SMILES. Check the input and RDKit environment.")
id_map = setNames(paste0("melloddy", seq_along(unique_smiles)), unique_smiles)
for (endpoint in names(processed)) {df = processed[[endpoint]]; ok = accepted[[endpoint]]; df$`Chemical ID`[ok] = unname(id_map[df$SMILES_Standardized[ok]]); processed[[endpoint]] = df}
name_data = do.call(rbind, lapply(processed, function(df) df[df$SMILES_Status %in% "accepted" & !is_missing(df$SMILES_Standardized) & !is_missing(df$`Chemical Name`), c("SMILES_Standardized", "Chemical Name"), drop = FALSE]))
name_map = character()
if (nrow(name_data)) {
  name_data$`Chemical Name` = trimws(name_data$`Chemical Name`)
  name_map = vapply(split(name_data$`Chemical Name`, name_data$SMILES_Standardized), function(x) {f = table(x); sort(names(f)[f == max(f)])[1]}, character(1))
}
merge_values = function(x) {
  x = trimws(as.character(x)); x = x[!is_missing(x)]
  if (!length(x)) return(NA_character_)
  vals = unlist(lapply(x, function(y) {
    if (grepl("^(\\[[^][]+\\])+$", y, perl = TRUE)) {
      m = gregexpr("\\[([^][]+)\\]", y, perl = TRUE); substring(regmatches(y, m)[[1]], 2L, nchar(regmatches(y, m)[[1]]) - 1L)
    } else y
  }), use.names = FALSE)
  vals = sort(unique(trimws(vals[!is_missing(vals)])))
  if (!length(vals)) return(NA_character_)
  if (length(vals) == 1L) return(vals)
  paste0("[", vals, "]", collapse = "")
}
safe_file = function(x) {y = gsub('[<>:"/\\\\|?*]', "_", x); y = sub("[. ]+$", "", y); if (!nzchar(y)) stop("Invalid output filename"); y}
filtered = list(); final = list(); excluded = integration_excluded
message("[4/6] Filtering and aggregating endpoints...")
for (endpoint in names(processed)) {
  message("  Processing: ", endpoint)
  df = processed[[endpoint]]
  value_col = if (endpoint %in% c("Caco-2", "SPIP", "Intestinal Effective Permeability")) "Measurement_Value_AtoB" else "Measurement_Value"
  if (!value_col %in% names(df)) stop(endpoint, ": missing measurement value column: ", value_col)
  raw = as.character(df[[value_col]]); val = suppressWarnings(as.numeric(trimws(raw)))
  # Peff: convert the actual value before filtering and averaging.
  peff_unit_factor = NULL
  if (endpoint %in% c("SPIP", "Intestinal Effective Permeability")) {
    u = tolower(trimws(as.character(df$Measurement_Unit)))
    u = gsub("[[:space:]]", "", u)
    u = gsub("−|–", "-", u)
    u = gsub("⁻⁶", "-6", u, fixed = TRUE)
    u = gsub("⁻⁴", "-4", u, fixed = TRUE)
    u = gsub("\\^", "", u)
    factor_map = c("10-6cm/s" = 1, "1e-6cm/s" = 1, "10(-6)cm/s" = 1,
                   "10-4cm/s" = 100, "1e-4cm/s" = 100, "10(-4)cm/s" = 100,
                   "10-5cm/s" = 10, "1e-5cm/s" = 10, "cm/s" = 1e6,
                   "cm/sec" = 1e6, "10-6cm/sec" = 1, "nm/s" = 0.1, "um/s" = 100,
                   "µm/s" = 100, "μm/s" = 100, "m/s" = 1e8, "cm/min" = 1e6/60,
                   "10-3cm/min" = 1000/60)
    peff_unit_factor = unname(factor_map[u])
  }
  reason = rep(NA_character_, nrow(df))
  fail_smiles = !(df$SMILES_Status %in% "accepted") | is_missing(df$SMILES_Standardized)
  reason[fail_smiles] = ifelse(is_missing(df$SMILES_Issue[fail_smiles]), "invalid_SMILES", paste0("SMILES: ", df$SMILES_Issue[fail_smiles]))
  put = function(reason, mask, label) {take = is.na(reason) & !is.na(mask) & mask; reason[take] = label; reason}
  reason = put(reason, is_missing(raw), "missing_value")
  reason = put(reason, !is.finite(val) & grepl("[", raw, fixed = TRUE), if (endpoint == "pKa") "pKa_multiple_value" else "multiple_value_not_used")
  reason = put(reason, !is.finite(val), "nonnumeric_or_nonfinite_value")
  if (!is.null(peff_unit_factor)) reason = put(reason, is.na(peff_unit_factor), "Peff_missing_or_unrecognized_unit")
  if (endpoint == "logP") reason = put(reason, is.finite(val) & val > 10, "logP_above_10")
  if (endpoint == "PPB") {reason = put(reason, is.finite(val) & val > 100, "PPB_above_100"); reason = put(reason, is.finite(val) & val < 0, "PPB_below_0")}
  if (endpoint %in% c("pKa", "logP")) reason = put(reason, !(trimws(as.character(df$Measurement_Class)) %in% c("실험데이터", "Experimental", "experimental")), paste0(endpoint, "_not_experimental"))
  if (any(!is.na(reason))) {rej = df[!is.na(reason), , drop = FALSE]; rej$Reason = reason[!is.na(reason)]; excluded[[paste0("preprocessing_", endpoint)]] = rej}
  keep = is.na(reason)
  df = df[keep, , drop = FALSE]
  if (!is.null(peff_unit_factor)) {
    val = val * peff_unit_factor / 100
    df$Measurement_Unit = rep("10-4 cm/s", nrow(df))
  }
  df[[value_col]] = val[keep]
  filtered[[endpoint]] = df
  group = interaction(df$Test_Subject, df$SMILES_Standardized, drop = TRUE, lex.order = TRUE)
  parts = split(seq_len(nrow(df)), group, drop = TRUE)
  numeric_cols = intersect(c("Measurement_Value", "Measurement_Value_AtoB", "Measurement_Value_BtoA", "Measurement_Value_acidic", "Measurement_Value_basic"), names(df))
  rows = lapply(parts, function(idx) {
    block = df[idx, , drop = FALSE]
    out = lapply(block, merge_values)
    out[["Test_Subject"]] = as.character(block$Test_Subject[1])
    for (nm in numeric_cols) {
      x = trimws(as.character(block[[nm]])); x = x[!is_missing(x)]
      nums = suppressWarnings(as.numeric(x))
      if (length(x) && all(is.finite(nums))) out[[nm]] = as.character(round(mean(nums), if (endpoint %in% c("SPIP", "Intestinal Effective Permeability")) 4 else 2))
    }
    out[["Chemical Name"]] = unname(name_map[block$SMILES_Standardized[1]])
    if (!length(out[["Chemical Name"]]) || is.na(out[["Chemical Name"]])) out[["Chemical Name"]] = NA_character_
    if (endpoint == "PPB") {
      out[[value_col]] = as.character(round(mean(as.numeric(block[[value_col]])) / 100, 4))
      out[["Measurement_Unit"]] = "fraction"
    }
    as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  })
  if (length(rows)) final[[endpoint]] = dplyr::bind_rows(rows) else {
    final[[endpoint]] = df[FALSE, , drop = FALSE]
  }
}
message("Calculating molecular weights...")
py_run_string("from rdkit.Chem import Descriptors\ndef calculate_mw(smiles):\n    return [Descriptors.MolWt(Chem.MolFromSmiles(s)) for s in smiles]")
mw_values = as.numeric(unlist(py$calculate_mw(as.list(unique_smiles)), use.names = FALSE))
if (length(mw_values) != length(unique_smiles) || any(!is.finite(mw_values))) stop("Molecular weight calculation failed.")
mw = data.frame(`Chemical ID` = unname(id_map[unique_smiles]), `Chemical Name` = unname(name_map[unique_smiles]), SMILES_Standardized = unique_smiles, Test = "Physicochem", Test_Type = "MW", Test_Subject = "-", Measurement_Type = "MW", Measurement_Relation = "=", Measurement_Value = round(mw_values, 2), Measurement_Unit = "g/mol", `Source Database` = "Calculated in-house", Reference = "RDKit Descriptors.MolWt", check.names = FALSE, stringsAsFactors = FALSE)
filtered[["MW"]] = mw; final[["MW"]] = mw
# Human Peff from Caco-2 supplements compounds without a measured SPIP value.
peff_endpoint = "Intestinal Effective Permeability"
peff_existing = filtered[[peff_endpoint]]
spip_smiles = character()
for (nm in intersect(c(peff_endpoint, "SPIP"), names(filtered))) {
  candidate = filtered[[nm]]
Source Database`) else rep("", nrow(candidate))
  ref = if ("Reference" %in% names(candidate)) as.character(candidate$Reference) else rep("", nrow(candidate))
  estimated = (!is.na(assay) & grepl("estimat", assay, ignore.case = TRUE)) |
              (!is.na(source) & source == "Calculated in-house" & !is.na(ref) & grepl("Caco-2 Papp to human Peff", ref, ignore.case = TRUE))
  spip_smiles = union(spip_smiles, as.character(candidate$SMILES_Standardized[!estimated]))
}
if ("Caco-2" %in% names(filtered)) {
  pe = filtered[["Caco-2"]]
  v = suppressWarnings(as.numeric(pe$Measurement_Value_AtoB))
  unit = gsub("[[:space:]−–]", "", tolower(as.character(pe$Measurement_Unit)))
  unit_ok = unit %in% c("10-6cm/s", "10^-6cm/s", "10⁻⁶cm/s", "1e-6cm/s", "10(-6)cm/s")
  eligible = is.finite(v) & v > 0 & unit_ok
  if (any(!eligible)) warning(sum(!eligible), " Caco-2 rows omitted from Peff estimation: non-positive value or unrecognized unit.", call. = FALSE)
  # Exclude structures with an eligible measured Peff, regardless of species.
  eligible = eligible & !(pe$SMILES_Standardized %in% spip_smiles)
  pe = pe[eligible, , drop = FALSE]; v = v[eligible]
  pe$Measurement_Value_AtoB = 10^(0.4926 * log10(v) - 0.1454)
  pe$Test_Type = rep(peff_endpoint, nrow(pe))
  pe$Test_Subject = rep("Human", nrow(pe))
  pe$Measurement_Type = rep("Peff", nrow(pe))
  pe$Measurement_Unit = rep("10-4 cm/s", nrow(pe))
  pe$`Source Database` = rep("Calculated in-house", nrow(pe))
  pe$Reference = rep("Sun et al. (2002); Caco-2 Papp to human Peff correlation", nrow(pe))
  pe$Assay = rep("Caco-2-based estimation", nrow(pe))
  pe$Membrane = rep("Caco-2", nrow(pe))
  pe$Comment = rep(NA_character_, nrow(pe))
  if (nrow(pe)) {
    combined = if (is.null(peff_existing)) pe else dplyr::bind_rows(peff_existing, pe)
    filtered[[peff_endpoint]] = combined
    message("  Additional Caco-2-based Peff rows: ", nrow(pe))
  }
}
# Rebuild one Peff representative per species and standardized structure.
# If an SPIP measurement exists, use SPIP values only; estimates remain in Filtered.
if (peff_endpoint %in% names(filtered)) {
  df = filtered[[peff_endpoint]]
  group = interaction(df$Test_Subject, df$SMILES_Standardized, drop = TRUE, lex.order = TRUE)
  parts = split(seq_len(nrow(df)), group, drop = TRUE)
  rows = lapply(parts, function(idx) {
    block = df[idx, , drop = FALSE]
    assay = if ("Assay" %in% names(block)) as.character(block$Assay) else rep("", nrow(block))
    measured = !is.na(assay) & grepl("SPIP|single.pass", assay, ignore.case = TRUE)
    if (any(measured)) block = block[measured, , drop = FALSE]
    out = lapply(block, merge_values)
    out[["Test_Subject"]] = as.character(block$Test_Subject[1])
    nums = suppressWarnings(as.numeric(as.character(block$Measurement_Value_AtoB)))
    out[["Measurement_Value_AtoB"]] = as.character(round(mean(nums), 4))
    out[["Chemical Name"]] = unname(name_map[block$SMILES_Standardized[1]])
    if (!length(out[["Chemical Name"]]) || is.na(out[["Chemical Name"]])) out[["Chemical Name"]] = NA_character_
    as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  })
  final[[peff_endpoint]] = if (length(rows)) dplyr::bind_rows(rows) else df[FALSE, , drop = FALSE]
}
clean_output = function(df, endpoint) {
  cols = c("Chemical ID", "Chemical Name", "SMILES_Standardized", "Test", "Test_Type",
           "Test_Subject", "Measurement_Type", "Measurement_Relation", "Measurement_Value",
           "Measurement_Unit", "Measurement_Conc", "Measurement_Temp", "Measurement_Condition",
           "Measurement_Class", "Comment", "Source Database", "Reference")
  if (endpoint == "pKa") {
    cols = append(cols, c("Measurement_Value_acidic", "Measurement_Value_basic"),
                  after = match("Measurement_Value", cols))
  }
  if (endpoint %in% c("Caco-2", "SPIP", "Intestinal Effective Permeability",
                      "Intestinal Effective Permeability - estimated")) {
    cols = sub("^Measurement_Value$", "Measurement_Value_AtoB", cols)
    cols = c(cols, "Assay", "Membrane")
  }
  if (endpoint == "PPB") cols = c(cols, "Sample_Matrix")
  for (nm in setdiff(cols, names(df))) df[[nm]] = rep(NA_character_, nrow(df))
  df[, cols, drop = FALSE]
}
for (endpoint in names(filtered)) filtered[[endpoint]] = clean_output(filtered[[endpoint]], endpoint)
for (endpoint in names(final)) final[[endpoint]] = clean_output(final[[endpoint]], endpoint)
if (length(excluded)) excluded_all = dplyr::bind_rows(excluded) else excluded_all = data.frame(Reason = character())
if (!"Reason" %in% names(excluded_all)) excluded_all$Reason = rep(NA_character_, nrow(excluded_all))
excluded_cols = c("Chemical ID", "Chemical Name", "SMILES_Standardized", "Test", "Test_Type",
                  "Test_Subject", "Measurement_Type", "Measurement_Relation", "Measurement_Value",
                  "Measurement_Value_acidic", "Measurement_Value_basic", "Measurement_Value_AtoB",
                  "Measurement_Unit", "Measurement_Conc", "Measurement_Temp", "Measurement_Condition",
                  "Measurement_Class", "Comment", "Source Database", "Reference",
                  "Assay", "Membrane", "Sample_Matrix", "Reason")
excluded_all = excluded_all[, intersect(excluded_cols, names(excluded_all)), drop = FALSE]
write_table = function(df, path) {
  if (nrow(df) + 1L > 1048576L || ncol(df) > 16384L) {
    utils::write.csv(df, paste0(path, ".csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  } else openxlsx::write.xlsx(df, paste0(path, ".xlsx"), overwrite = TRUE, rowNames = FALSE, keepNA = FALSE)
}
# Split each endpoint by known species; unspecified subjects keep an unsuffixed name.
split_by_species = function(df, endpoint) {
  subject = trimws(as.character(df$Test_Subject))
  subject[is.na(subject) | !(subject %in% c("Human", "Rat", "Mouse"))] = ""
  groups = unique(subject)
  result = list()
  for (species in groups) {
    suffix = if (nzchar(species)) paste0("(", species, ")") else ""
    result[[paste0(endpoint, suffix)]] = df[subject == species, , drop = FALSE]
  }
  result
}
output_filtered = list(); output_final = list()
for (endpoint in names(filtered)) {
  parts_filtered = split_by_species(filtered[[endpoint]], endpoint)
  parts_final = split_by_species(final[[endpoint]], endpoint)
  for (nm in names(parts_filtered)) output_filtered[[nm]] = parts_filtered[[nm]]
  for (nm in names(parts_final)) output_final[[nm]] = parts_final[[nm]]
}
output_names = union(names(output_filtered), names(output_final))
output_safe = vapply(output_names, safe_file, character(1))
if (anyDuplicated(tolower(output_safe))) stop("Output filenames collide.")
message("[5/6] Saving output files...")
for (folder in c("Filtered", "AI-ready")) dir.create(file.path(dir_output, folder), recursive = TRUE, showWarnings = FALSE)
for (i in seq_along(output_names)) {
  nm = output_names[i]
  if (!is.null(output_filtered[[nm]])) write_table(output_filtered[[nm]], file.path(dir_output, "Filtered", output_safe[i]))
  if (!is.null(output_final[[nm]])) write_table(output_final[[nm]], file.path(dir_output, "AI-ready", output_safe[i]))
}
write_table(excluded_all, file.path(dir_output, "Excluded_samples"))
message("[6/6] Preprocessing complete: ", normalizePath(dir_output, winslash = "/", mustWork = FALSE))
invisible(list(filtered = filtered, ai_ready = final, excluded = excluded_all))
}


# Preferred function name; preprocessing remains available for compatibility.
process_admet = preprocessing
