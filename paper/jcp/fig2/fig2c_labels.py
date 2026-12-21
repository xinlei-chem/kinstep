"""Print Origin label replacements for Fig. 2(c) from the Table III comparisons."""
import csv
import json
import math
from pathlib import Path
from statistics import median


def power_of_ten(exponent):
    return rf"10\p155(\+({exponent}))"


def scientific(value, digits):
    mantissa, exponent = f"{value:.{digits - 1}e}".split("e")
    return f"{mantissa} \u00d7 {power_of_ten(int(exponent))}"


def labels():
    root = Path(__file__).resolve().parent
    scan = json.loads((root / "numbers.json").read_text())["table_III"]
    with (root.parent / "tables/tableIII_catmap/catmap_conditions.csv").open() as fh:
        same = [r for r in csv.DictReader(fh) if r["classification"] == "same_solution"]
    balanced = [r for r in same if float(r["catmap_balance"]) < 1e-10]
    coverage = [float(r["coverage_abs_max"]) for r in same]
    rates = [median(float(r[f"rate{j}_rel"]) for r in balanced) for j in (1, 2, 3)]
    exponent = math.floor(math.log10(max(rates)))
    coefficients = ", ".join(f"{v / 10**exponent:.1f}" for v in rates)
    cov = scan["coverages"]
    scan_values = (max(cov["value"], cov["vacancy_max"]),
                   scan["reversibilities"]["value"], scan["net_rate"]["value"])
    return {
        "heading": r"\b((c)  Selected comparisons (maximum relative deviation unless noted))",
        "rows": {
            "CATKINAS coverage / Z / rate": [
                "CATKINAS coverage (incl. vacancies) / Z / rate",
                "; ".join(scientific(v, 3) for v in scan_values)],
            "CatMAP coverage": [
                f"CatMAP coverage, absolute ({len(same)} points)",
                f"{scientific(max(coverage), 3)} (median {scientific(median(coverage), 3)})"],
            "CatMAP net rates": [
                f"CatMAP step rates, relative medians ({len(balanced)} points)",
                f"({coefficients}) \u00d7 {power_of_ten(exponent)}"],
        },
    }


if __name__ == "__main__":
    print(json.dumps(labels(), indent=2, ensure_ascii=True))
