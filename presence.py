"""Presence of a catalog locus in each library, and the catalog's class.

The thresholds come from the config's `presence` block and are not calibrated.
"""

DEFAULTS = {"min_reads": 10.0, "min_rpm": 1.0}

ABSENT, DETECTED, CONFIRMED = "absent", "detected", "confirmed"
DISCORDANT, UNEVALUABLE = "discordant", "unevaluable"
VARIABLE = "variable"


def validate_presence_config(cfg):
    """The `presence` block, completed with the defaults, values as floats."""
    cfg = dict(cfg or {})
    unknown = sorted(set(cfg) - set(DEFAULTS))
    if unknown:
        raise ValueError(f"config presence: unknown key(s) {', '.join(unknown)}")
    out = {}
    for key, default in DEFAULTS.items():
        value = cfg.get(key, default)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or value < 0:
            raise ValueError(f"config presence.{key} must be a number >= 0 "
                             f"(got {value!r})")
        out[key] = float(value)
    return out


def state(lib, group, cfg):
    """State of one library on one locus, against its own group's average.

    miRNA comes from the BED, not from signatures, so it is only detected or
    absent. `ambiguous` never confirms. A different class under a review flag
    is not evidence against the group's class: unevaluable, not discordant.
    """
    if lib.reads < cfg["min_reads"] or lib.reads_rpm < cfg["min_rpm"]:
        return ABSENT
    if group.cls == "miRNA":
        return DETECTED
    if lib.cls == "ambiguous":
        return UNEVALUABLE
    if lib.cls == group.cls:
        return CONFIRMED
    if not lib.review:
        return DISCORDANT
    return UNEVALUABLE


def catalog_class(group_cls, detected_groups, calling_groups):
    """Class shared by the groups that detect the locus (by those that called
    it when none detects); `variable` when they disagree.
    """
    names = detected_groups or calling_groups
    classes = {group_cls[g] for g in names if g in group_cls}
    if len(classes) == 1:
        return classes.pop()
    return VARIABLE if classes else ""
