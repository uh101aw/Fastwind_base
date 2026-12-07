#!/usr/bin/env python3
"""
Helper routines for parsing, validating, and formatting Fastwind v10/11 INDAT.DAT files.
Follows Fastwind User Manual (J. Puls, 2026), Chapter I/IV.1.
"""

import re

# Maximum allowed length for the model directory name (Line 1).
# Shared across parsing, validation, and formatting so all checks stay consistent.
MAX_MODNAME_LENGTH = 30

# Centralized numeric parameter bounds table:
#   key: (min_val, max_val, strict_min, strict_max)
#   Use None for unbounded sides; strict_min=True means '>', False means '>=', 
#   and analogous for strict_max
PARAM_LIMITS = {
    "teff":        (7500.0,   100000.0, False, False),
    "logg":        (1.0,      10.0,     False, False),
    "rstar":       (1.0,      None,     False, False),
    "rmax":        (1.0,      None,     True,  False),
    "tmin":        (0.2,      1.0,      False, False),
    "mdot":        (1.0e-13,  1.0e-3,   False, False),
    "vmin":        (0.01,     None,     False, False),
    "vinf":        (1.0,      10000.0,  False, False),
    "beta":        (0.05,     10.0,     False, False),
    "vdiv":        (0.01,     None,     False, False),
    "yhein":       (0.0,      None,     False, False),
    "vturb":       (0.0,      None,     False, False),
    "metallicity": (0.0,      None,     False, False),
}

# Allowed custom elements in Line 13_a:
# Range Li (Z=3) to Zn (Z=30), excluding H and He, in ALL CAPITAL letters.
VALID_ELEMENTS = {
    "LI", "BE", "B", "C", "N", "O", "F", "NE",
    "NA", "MG", "AL", "SI", "P", "S", "CL", "AR",
    "K", "CA", "SC", "TI", "V", "CR", "MN", "FE",
    "CO", "NI", "CU", "ZN",
}


def split_tokens(text):
    """Split a string on whitespace and/or commas, ignoring empty pieces."""
    if not text:
        return []
    return [tok for tok in re.split(r"[\s,]+", text.strip()) if tok]


def parse_float(tok):
    """Parse a Fortran/Python float token (supports 'd'/'D' exponent notation)."""
    cleaned = str(tok).strip().replace("D", "E").replace("d", "e")
    return float(cleaned)


def parse_float_array(text):
    """Parse a whitespace- or comma-separated list of floats."""
    toks = split_tokens(text)
    return [parse_float(tok) for tok in toks]


def format_num_preserve(raw_str):
    """
    Preserve user's numeric representation (including decimal point or D/E notation)
    while normalizing 'd'/'D' to 'E' if needed.
    """
    s = str(raw_str).strip()
    if not s:
        return s
    return s.replace("d", "E").replace("D", "E")


def parse_bool_char(tok):
    """Normalize Fortran logical tokens (T, TRUE, F, FALSE) to 'T' or 'F'."""
    t = str(tok).strip().upper()
    if t in ("T", "TRUE"):
        return "T"
    if t in ("F", "FALSE"):
        return "F"
    return t


def _normalize_source_lines(source):
    """Accept either a file path (str/Path) or a raw string of INDAT.DAT text."""
    if isinstance(source, str) and ("\n" in source or "\r" in source):
        raw_lines = source.splitlines()
    else:
        with open(source, "r", encoding="utf-8", errors="replace") as f:
            raw_lines = f.read().splitlines()
    return [line.strip() for line in raw_lines if line.strip()]


def parse_indat_file(source):
    """
    Parse an existing INDAT.DAT file (or multi-line string) into a dictionary
    matching the GUI field keys.
    Returns (data_dict, warnings_list).
    """
    lines = _normalize_source_lines(source)

    if len(lines) < 11:
        raise ValueError(f"INDAT.DAT has only {len(lines)} non-empty lines; expected at least 11.")

    data = {}
    warnings = []

    # Line 1: Model directory name in single quotes (up to MAX_MODNAME_LENGTH chars)
    l1 = lines[0]
    m_quote = re.search(r"['\"]([^'\"]*)['\"]", l1)
    if m_quote:
        data["modname"] = m_quote.group(1).strip()
    else:
        data["modname"] = l1.strip("'\"").strip()
    if len(data["modname"]) > MAX_MODNAME_LENGTH:
        warnings.append(
            f"Line 1: Model name '{data['modname']}' exceeds {MAX_MODNAME_LENGTH} characters."
        )

    # Line 2: optneupdate, helone, itlast, itmore
    t2 = split_tokens(lines[1])
    if len(t2) < 4:
        raise ValueError(f"Line 2 requires 4 values (optneupdate, helone, itlast, itmore), got: {lines[1]}")
    data["optneupdate"] = parse_bool_char(t2[0])
    data["helone"] = parse_bool_char(t2[1])
    data["itlast"] = t2[2]
    data["itmore"] = t2[3]

    # Line 3: optmixed
    t3 = split_tokens(lines[2])
    if len(t3) < 1:
        raise ValueError("Line 3 (optmixed) is empty.")
    data["optmixed"] = t3[0]

    # Line 4: teff, logg, rstar
    t4 = split_tokens(lines[3])
    if len(t4) < 3:
        raise ValueError(f"Line 4 requires 3 values (Teff, logg, Rstar), got: {lines[3]}")
    data["teff"] = t4[0]
    data["logg"] = t4[1]
    data["rstar"] = t4[2]

    # Line 5: rmax, tmin
    t5 = split_tokens(lines[4])
    if len(t5) < 2:
        raise ValueError(f"Line 5 requires 2 values (Rmax, Tmin), got: {lines[4]}")
    data["rmax"] = t5[0]
    data["tmin"] = t5[1]

    # Line 6: mdot, vmin, vinf, beta, vdiv
    t6 = split_tokens(lines[5])
    if len(t6) < 5:
        raise ValueError(f"Line 6 requires 5 values (Mdot, vmin, vinf, beta, vdiv), got: {lines[5]}")
    data["mdot"] = t6[0]
    data["vmin"] = t6[1]
    data["vinf"] = t6[2]
    data["beta"] = t6[3]
    data["vdiv"] = t6[4]

    # Line 7: yhein, xihe
    t7 = split_tokens(lines[6])
    if len(t7) < 2:
        raise ValueError(f"Line 7 requires 2 values (YHe, XIHE), got: {lines[6]}")
    data["yhein"] = t7[0]
    data["xihe"] = t7[1]

    # Line 8: optmod, optlucy, megas, accel, optcmf1
    t8 = split_tokens(lines[7])
    if len(t8) < 5:
        raise ValueError(f"Line 8 requires 5 logical values, got: {lines[7]}")
    data["optmod"] = parse_bool_char(t8[0])
    data["optlucy"] = parse_bool_char(t8[1])
    data["megas"] = parse_bool_char(t8[2])
    data["accel"] = parse_bool_char(t8[3])
    data["optcmf1"] = parse_bool_char(t8[4])

    # Line 9: vturb, metallicity, lines, lines_in_model
    t9 = split_tokens(lines[8])
    if len(t9) < 4:
        raise ValueError(f"Line 9 requires 4 values (vturb, Z, lines, lines_in_model), got: {lines[8]}")
    data["vturb"] = t9[0]
    data["metallicity"] = t9[1]
    data["lines"] = parse_bool_char(t9[2])
    data["lines_in_model"] = parse_bool_char(t9[3])

    # Line 10: enatcor, expansion, set_first, set_step
    t10 = split_tokens(lines[9])
    if len(t10) < 4:
        raise ValueError(f"Line 10 requires 4 values (enatcor, expansion, set_first, set_step), got: {lines[9]}")
    data["enatcor"] = parse_bool_char(t10[0])
    data["expansion"] = parse_bool_char(t10[1])
    data["set_first"] = t10[2]
    data["set_step"] = t10[3]

    # Line 11: Optional THICK header + clumping arrays
    idx = 10
    first_11 = split_tokens(lines[idx])
    # THICK must appear alone on line 11_a1 with no trailing tokens on that line.
    if first_11 and first_11[0].upper() == "THICK":
        if len(first_11) > 1:
            raise ValueError(
                f"Line 11_a1 ('THICK') must be alone on its line; unexpected trailing tokens: {first_11[1:]}"
            )
        data["optthick"] = "T"
        idx += 1
        if idx + 3 >= len(lines):
            raise ValueError("Optically thick clumping (THICK) requires 4 clumping parameter lines (11_a2..11_a5).")
        data["clump_params"] = " ".join(split_tokens(lines[idx]))
        data["fic_field"] = " ".join(split_tokens(lines[idx + 1]))
        data["fvel_field"] = " ".join(split_tokens(lines[idx + 2]))
        data["hpor_field"] = " ".join(split_tokens(lines[idx + 3]))
        idx += 4
    else:
        data["optthick"] = ""
        data["clump_params"] = " ".join(first_11)
        idx += 1

    # Line 12: Present ONLY if optlucy == F
    if data["optlucy"] == "F":
        if idx >= len(lines):
            raise ValueError("optlucy is F, but Line 12 (hopfself) is missing.")
        t12_1 = split_tokens(lines[idx])
        hopfself = parse_bool_char(t12_1[0])
        data["hopfself"] = hopfself
        idx += 1
        if hopfself == "F":
            if idx >= len(lines):
                raise ValueError("hopfself is F, but Line 12_a2 (qinf, q0, gamma) is missing.")
            t12_2 = split_tokens(lines[idx])
            if len(t12_2) < 3:
                raise ValueError(f"Line 12_a2 requires 3 values (qinf, q0, gamma), got: {lines[idx]}")
            data["qinf"] = t12_2[0]
            data["q0"] = t12_2[1]
            data["gamma"] = t12_2[2]
            idx += 1

    # Remaining lines: Line 13_a (custom element abundances) and/or Line 13_b (XRAYS)
    abund_slot = 1
    data["include_xrays"] = False
    while idx < len(lines):
        toks = split_tokens(lines[idx])
        if not toks:
            idx += 1
            continue
        head = toks[0].upper()
        if head == "XRAYS":
            data["include_xrays"] = True
            if len(toks) >= 2:
                data["xray_fx"] = toks[1]
            idx += 1
            if idx >= len(lines):
                raise ValueError("XRAYS header found, but shock parameters line (13_b2) is missing.")
            data["xray_params"] = " ".join(split_tokens(lines[idx]))
            idx += 1
        else:
            if len(toks) < 2:
                warnings.append(f"Ignored unrecognized trailing line {idx + 1}: {lines[idx]}")
            elif abund_slot <= 28:
                data[f"el_{abund_slot}"] = head
                data[f"ab_{abund_slot}"] = toks[1]
                abund_slot += 1
            else:
                warnings.append(f"Exceeded 28 custom elements; ignored {head} {toks[1]}.")
            idx += 1

    data["_abund_count"] = abund_slot - 1
    return data, warnings


def validate_indat_values(values):
    """
    Validate all collected GUI values against Fastwind v10/11 rules.
    Returns (errors, warnings), where each item is a (field_key, message) tuple.
    An empty errors list means the inputs are valid to save/format.
    """
    errors = []
    warnings = []

    def g(k):
        return str(values.get(k, "")).strip()

    def check_float(key, label, required=True, min_val=None, max_val=None, strict_min=False, strict_max=False):
        raw = g(key)
        if not raw:
            if required:
                errors.append((key, f"Missing required value for {label}."))
            return None
        try:
            val = parse_float(raw)
        except ValueError:
            errors.append((key, f"Invalid number for {label}: '{raw}'."))
            return None
        if min_val is not None:
            if (strict_min and val <= min_val) or (not strict_min and val < min_val):
                op = ">" if strict_min else ">="
                errors.append((key, f"{label} must be {op} {min_val} (got {val})."))
        if max_val is not None:
            if (strict_max and val >= max_val) or (not strict_max and val > max_val):
                op = "<" if strict_max else "<="
                errors.append((key, f"{label} must be {op} {max_val} (got {val})."))
        return val

    def check_bounded_float(key, label, required=True):
        min_val, max_val, strict_min, strict_max = PARAM_LIMITS.get(
            key, (None, None, False, False)
        )
        return check_float(
            key,
            label,
            required=required,
            min_val=min_val,
            max_val=max_val,
            strict_min=strict_min,
            strict_max=strict_max,
        )

    def check_int(key, label, required=True, min_val=None):
        raw = g(key)
        if not raw:
            if required:
                errors.append((key, f"Missing required integer for {label}."))
            return None
        try:
            val = int(raw)
        except ValueError:
            errors.append((key, f"Invalid integer for {label}: '{raw}'."))
            return None
        if min_val is not None and val < min_val:
            errors.append((key, f"{label} must be >= {min_val} (got {val})."))
        return val

    # Line 1: Model directory name (no quotes permitted, max MAX_MODNAME_LENGTH chars)
    modname = g("modname")
    if not modname:
        errors.append(("modname", "Line 1: Model name is required."))
    else:
        if "'" in modname or '"' in modname:
            errors.append(("modname", "Line 1: Model name must not contain single (') or double (\") quotes."))
        if len(modname) > MAX_MODNAME_LENGTH:
            errors.append(("modname", f"Line 1: Model name must be at most {MAX_MODNAME_LENGTH} characters (got {len(modname)})."))

    # Check logical flags (expansion is validated separately so a blank value emits one error)
    bool_checks = [
        ("optneupdate", "Line 2: optneupdate"),
        ("helone", "Line 2: helone"),
        ("optmod", "Line 8: optmod"),
        ("optlucy", "Line 8: optlucy"),
        ("megas", "Line 8: megas"),
        ("accel", "Line 8: accel"),
        ("optcmf1", "Line 8: optcmf1"),
        ("lines", "Line 9: lines"),
        ("lines_in_model", "Line 9: lines_in_model"),
        ("enatcor", "Line 10: enatcor"),
    ]
    for key, label in bool_checks:
        val = g(key).upper()
        if val not in ("T", "TRUE", "F", "FALSE"):
            errors.append((key, f"{label}: must be 'T' or 'F' (got '{g(key)}')."))

    # Line 10 constraint: currently only expansion = F is allowed (single error even if blank)
    exp_val = g("expansion").upper()
    if exp_val not in ("F", "FALSE"):
        errors.append(("expansion", f"Line 10: expansion must be 'F' (currently only F is allowed; got '{g('expansion')}')."))

    # Line 12: Hopf function parameters when optlucy = F
    if g("optlucy").upper() in ("F", "FALSE"):
        hself = g("hopfself").upper()
        if hself not in ("T", "TRUE", "F", "FALSE"):
            errors.append(("hopfself", "Line 12_a1: hopfself is required ('T' or 'F') when optlucy = F."))
        elif hself in ("F", "FALSE"):
            check_float("qinf", "Line 12_a2: qinf", required=True)
            check_float("q0", "Line 12_a2: q0", required=True)
            check_float("gamma", "Line 12_a2: gamma", required=True)

    # Line 2 integers
    check_int("itlast", "Line 2: itlast (n1)", required=True, min_val=0)
    check_int("itmore", "Line 2: itmore (n2)", required=True, min_val=0)

    # Line 3: optmixed
    optmixed = check_float("optmixed", "Line 3: optmixed", required=True)
    if optmixed is not None and optmixed != 0.0:
        errors.append(("optmixed", f"Line 3: optmixed must be 0. (currently only 0. is allowed, got {optmixed})."))

    # Line 4: Stellar parameters
    check_bounded_float("teff", "Line 4: Teff [K]", required=True)
    check_bounded_float("logg", "Line 4: log g [cgs]", required=True)
    check_bounded_float("rstar", "Line 4: R / Rsun", required=True)

    # Line 5: Rmax & Tmin
    check_bounded_float("rmax", "Line 5: Rmax / Rstar", required=True)
    check_bounded_float("tmin", "Line 5: Tmin / Teff", required=True)

    # Line 6: Wind parameters
    check_bounded_float("mdot", "Line 6: Mdot [Msun/yr]", required=True)
    check_bounded_float("vmin", "Line 6: vmin [km/s]", required=True)
    check_bounded_float("vinf", "Line 6: vinf [km/s]", required=True)
    check_bounded_float("beta", "Line 6: beta", required=True)
    check_bounded_float("vdiv", "Line 6: vdiv [v_sound]", required=True)

    # Line 7: Helium abundance & XIHE (accepts both int and float forms such as 0, 1, 2 or 2., 2.0)
    check_bounded_float("yhein", "Line 7: N(He)/N(H)", required=True)
    teff_val = None
    try:
        if g("teff"):
            teff_val = parse_float(g("teff"))
    except ValueError:
        teff_val = None

    xihe = check_float("xihe", "Line 7: XIHE", required=True)
    if xihe is not None:
        if xihe not in (0.0, 1.0, 2.0):
            errors.append(("xihe", f"Line 7: XIHE must be 0 (A-stars), 1 (B-stars), or 2 (O-stars) (got {xihe})."))
        elif teff_val is not None and teff_val > 0.0:
            if teff_val < 12000.0 and xihe != 0.0:
                warnings.append((
                    "xihe",
                    f"Line 7: XIHE = {g('xihe')} might be inconsistent with Teff = {g('teff')} K (expected 0 for A-stars, Teff < 12,000 K)."
                ))
            elif 12000.0 <= teff_val < 25000.0 and xihe != 1.0:
                warnings.append((
                    "xihe",
                    f"Line 7: XIHE = {g('xihe')} might be inconsistent with Teff = {g('teff')} K (expected 1 for B-stars, 12,000 <= Teff < 25,000 K)."
                ))
            elif teff_val >= 25000.0 and xihe != 2.0:
                warnings.append((
                    "xihe",
                    f"Line 7: XIHE = {g('xihe')} might be inconsistent with Teff = {g('teff')} K (expected 2 for O-stars, Teff >= 25,000 K)."
                ))

    # Line 9: vturb & metallicity
    check_bounded_float("vturb", "Line 9: vturb [km/s]", required=True)
    z_val = check_bounded_float("metallicity", "Line 9: metallicity [Z_sun]", required=True)

    # Line 10: set_first & set_step
    check_int("set_first", "Line 10: set_first", required=True, min_val=1)
    check_int("set_step", "Line 10: set_step", required=True, min_val=1)

    # Line 11: Wind clumping
    clump_raw = g("clump_params")
    clump_vals = None
    if not clump_raw:
        errors.append(("clump_params", "Line 11_a2: Clumping parameters are required (e.g. '1, 0.1, 0.2' for unclumped)."))
    else:
        try:
            clump_vals = parse_float_array(clump_raw)
            if not (1 <= len(clump_vals) <= 10):
                errors.append(("clump_params", f"Line 11_a2: Must contain 1 to 10 values (got {len(clump_vals)})."))
        except ValueError:
            errors.append(("clump_params", "Line 11_a2: Clumping parameters must be valid numbers separated by spaces or commas."))

    optthick_val = g("optthick").upper()
    if optthick_val in ("T", "TRUE", "THICK", "THICK T"):
        if len(split_tokens(g("optthick"))) > 1:
            errors.append(("optthick", "Line 11_a1: 'THICK' must be alone without trailing tokens."))
        thick_keys = [
            ("fic_field", "Line 11_a3 (fic)"),
            ("fvel_field", "Line 11_a4 (fvel)"),
            ("hpor_field", "Line 11_a5 (hpor)"),
        ]
        lengths = []
        if clump_vals is not None:
            lengths.append(len(clump_vals))
        for tkey, tlabel in thick_keys:
            traw = g(tkey)
            if not traw:
                errors.append((tkey, f"Missing required array for optthick -> {tlabel}"))
            else:
                try:
                    tvals = parse_float_array(traw)
                    if not (1 <= len(tvals) <= 10):
                        errors.append((tkey, f"{tlabel}: Must contain 1 to 10 values (got {len(tvals)})."))
                    lengths.append(len(tvals))
                except ValueError:
                    errors.append((tkey, f"{tlabel}: Must contain valid numbers."))
        if len(lengths) == 4 and len(set(lengths)) > 1:
            msg = f"Line 11_a2..11_a5: All 4 clumping arrays must have the exact same number of parameters (got {lengths})."
            for k in ("clump_params", "fic_field", "fvel_field", "hpor_field"):
                errors.append((k, msg))
    elif optthick_val not in ("", "F", "FALSE"):
        errors.append(("optthick", "Line 11_a1: optthick must be 'T', 'F', or left empty."))

    # Line 13_a: Custom element abundances (up to 28 unique elements, warning on non-uppercase manual entry)
    seen_elements = set()
    for slot in range(1, 29):
        el_raw = g(f"el_{slot}")
        ab_raw = g(f"ab_{slot}")
        if not el_raw and not ab_raw:
            continue
        if el_raw and not ab_raw:
            errors.append((f"ab_{slot}", f"Line 13_a (Slot {slot}): Element '{el_raw}' is missing its abundance value."))
        if ab_raw and not el_raw:
            errors.append((f"el_{slot}", f"Line 13_a (Slot {slot}): Abundance '{ab_raw}' is missing its element symbol."))
        if el_raw:
            if el_raw != el_raw.upper():
                warnings.append((
                    f"el_{slot}",
                    f"Line 13_a (Slot {slot}): Element '{el_raw}' is not in ALL CAPITAL letters (will be written as '{el_raw.upper()}')."
                ))
            el_up = el_raw.upper()
            if el_up not in VALID_ELEMENTS:
                errors.append((
                    f"el_{slot}",
                    f"Line 13_a (Slot {slot}): Element '{el_raw}' is not allowed (must be in range LI to ZN, without H and HE)."
                ))
            elif el_up in seen_elements:
                errors.append((f"el_{slot}", f"Line 13_a (Slot {slot}): Duplicate element '{el_up}' (element names must be unique)."))
            else:
                seen_elements.add(el_up)
        if ab_raw:
            try:
                parse_float(ab_raw)
            except ValueError:
                errors.append((f"ab_{slot}", f"Line 13_a (Slot {slot}): Abundance '{ab_raw}' must be a valid number."))

    for slot in range(29, 30):
        if g(f"el_{slot}") or g(f"ab_{slot}"):
            errors.append((f"el_{slot}", "Line 13_a: Maximum of 28 custom elements is allowed."))

    # Line 13_b: XRAYS
    if values.get("include_xrays"):
        if z_val is not None and z_val == 0.0:
            errors.append(("metallicity", "Line 13_b (XRAYS): Wind-embedded X-rays are not allowed when metallicity Z = 0."))
        check_float("xray_fx", "Line 13_b1: f_X (or n_s0)", required=True)
        xraw = g("xray_params")
        if not xraw:
            errors.append(("xray_params", "Line 13_b2: Missing shock parameters (gamx, mx, rminx, uinfx, px)."))
        else:
            try:
                xvals = parse_float_array(xraw)
                if len(xvals) != 5:
                    errors.append(("xray_params", f"Line 13_b2: Expected exactly 5 values (gamx, mx, rminx, uinfx, px), got {len(xvals)}."))
            except ValueError:
                errors.append(("xray_params", "Line 13_b2: Shock parameters must be 5 valid numbers."))

    return errors, warnings


def format_indat_lines(values):
    """Build exact INDAT.DAT text lines matching Fastwind v10/11 conventions."""
    g = lambda k: str(values.get(k, "")).strip()
    num = lambda k: format_num_preserve(g(k))
    b = lambda k: parse_bool_char(g(k))

    out = []
    # Line 1: model directory name in single quotes
    out.append(f"'{g('modname')}'")

    # Line 2
    out.append(f"{b('optneupdate')}  {b('helone')}   {int(g('itlast'))}   {int(g('itmore'))}")

    # Line 3
    out.append(f"{num('optmixed')}")

    # Line 4
    out.append(f"{num('teff'):<12s}  {num('logg'):<12s}  {num('rstar'):<12s}".rstrip())

    # Line 5
    out.append(f"{num('rmax'):<12s}  {num('tmin'):<12s}".rstrip())

    # Line 6
    out.append(
        f"{num('mdot'):<14s}  {num('vmin'):<8s}  {num('vinf'):<8s}  "
        f"{num('beta'):<8s}  {num('vdiv'):<8s}".rstrip()
    )

    # Line 7
    out.append(f"{num('yhein'):<12s}  {num('xihe')}")

    # Line 8
    out.append(f"{b('optmod')}  {b('optlucy')}  {b('megas')}  {b('accel')}  {b('optcmf1')}")

    # Line 9
    out.append(f"{num('vturb'):<10s}  {num('metallicity'):<10s}  {b('lines')}  {b('lines_in_model')}")

    # Line 10
    out.append(f"{b('enatcor')}  {b('expansion')}   {int(g('set_first'))}   {int(g('set_step'))}")

    # Line 11 (two-space join keeps tokens distinct even when long)
    optthick = g("optthick").upper()
    is_thick = optthick in ("T", "TRUE", "THICK", "THICK T")
    if is_thick:
        out.append("THICK")
    clump_toks = [format_num_preserve(tok) for tok in split_tokens(g("clump_params"))]
    out.append("  ".join(f"{tok:<10s}" for tok in clump_toks).rstrip())
    if is_thick:
        for k in ("fic_field", "fvel_field", "hpor_field"):
            arr_toks = [format_num_preserve(tok) for tok in split_tokens(g(k))]
            out.append("  ".join(f"{tok:<10s}" for tok in arr_toks).rstrip())

    # Line 12 (only if optlucy == F)
    if parse_bool_char(g("optlucy")) == "F":
        hopfself = parse_bool_char(g("hopfself"))
        out.append(f"{hopfself}")
        if hopfself == "F":
            out.append(f"{num('qinf'):<10s}  {num('q0'):<10s}  {num('gamma')}")

    # Line 13_a (up to 28 elements)
    for slot in range(1, 29):
        el = g(f"el_{slot}").upper()
        ab = g(f"ab_{slot}")
        if el and ab:
            out.append(f"{el:<4s} {format_num_preserve(ab)}")

    # Line 13_b (XRAYS)
    if values.get("include_xrays"):
        x_toks = [format_num_preserve(tok) for tok in split_tokens(g("xray_params"))]
        out.append(f"XRAYS {num('xray_fx')}")
        out.append("  ".join(f"{tok:<10s}" for tok in x_toks).rstrip())

    return out