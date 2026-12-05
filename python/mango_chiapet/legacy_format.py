from decimal import Decimal


def format_number(field: str) -> str:
    """Format a numeric field as in the legacy R write.table output."""
    value = Decimal(format(float(field), ".15g")).normalize()
    if value.is_zero():
        return "0"
    if not value.is_finite():
        return {"NaN": "NA", "Infinity": "Inf", "-Infinity": "-Inf"}[str(value)]
    fixed = format(value, "f")
    mantissa, exponent = format(value, "e").split("e")
    scientific = f"{mantissa}e{int(exponent):+03d}"
    return scientific if len(scientific) < len(fixed) else fixed
