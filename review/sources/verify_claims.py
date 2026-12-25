import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def page_text(pdf_name, page):
    result = subprocess.run(
        ["pdftotext", "-f", str(page), "-l", str(page), "-layout", str(ROOT / pdf_name), "-"],
        capture_output=True,
        text=True,
        check=True,
    )
    return re.sub(r"\s+", " ", result.stdout)


CLAIMS = [
    ("NF7", "2612.27390.pdf", 2, r"2\.1,\s*5\.0,\s*14\.2", "NuFit7 abstract Δχ² values"),
    ("NF7", "2612.27390.pdf", 7, r"0\.3039\s*\+0\.0054", "NuFit7 Table 2 sin²θ12 NO"),
    ("NF7", "2612.27390.pdf", 7, r"0\.480\s*\+0\.076", "NuFit7 Table 2 sin²θ23 NO"),
    ("NF7", "2612.27390.pdf", 7, r"0\.02240\s*\+0\.00052", "NuFit7 Table 2 sin²θ13 NO"),
    ("NF7", "2612.27390.pdf", 7, r"207\s*\+24", "NuFit7 Table 2 δCP NO IC23"),
    ("NF7", "2612.27390.pdf", 7, r"2\.514\s*\+0\.015", "NuFit7 Table 2 Δm²3ℓ NO IC23"),
    ("NF7", "2612.27390.pdf", 7, r"2\.506\s*\+0\.014", "NuFit7 Table 2 Δm²3ℓ NO tables"),
    ("NF7", "2612.27390.pdf", 7, r"0\.02237\s*\+0\.00052", "NuFit7 Table 2 sin²θ13 NO tables"),
    ("NF7", "2612.27390.pdf", 13, r"7\.388\s*\+0\.079", "NuFit7 Eq. (3.1) JUNO-only Δm²21"),
    ("NF7", "2612.27390.pdf", 13, r"0\.3034\s*\+0\.0069", "NuFit7 Eq. (3.1) JUNO-only sin²θ12"),
    ("NF7", "2612.27390.pdf", 14, r"16\.39", "NuFit7 Eq. (3.2) JUNO vs SK-reactor χ²PG"),
    ("NF7", "2612.27390.pdf", 14, r"2\.76", "NuFit7 Eq. (3.2) p-value"),
    ("NF7", "2612.27390.pdf", 14, r"reduced the solar-reactor tension below 2σ", "NuFit7 solar-reactor tension"),
    ("NF7", "2612.27390.pdf", 14, r"0\.03 × 10−5", "NuFit7 SK-reactor removal shift"),
    ("NF7", "2612.27390.pdf", 14, r"difficult to foresee a physical interpretation", "NuFit7 reactor tension interpretation"),
    ("NF7", "2612.27390.pdf", 17, r"CP conservation is disfavoured by ∆χ2 = 14\.2\(18\.9\)", "NuFit7 IO CP conservation exclusion"),
    ("NF7", "2612.27390.pdf", 17, r"2\.7%", "NuFit7 T2K-NOvA compatibility p-value"),
    ("NF7", "2612.27390.pdf", 17, r"second octant around θ23 ≈ 48◦", "NuFit7 IO octant"),
    ("NF7", "2612.27390.pdf", 18, r"∆χ2IO−NO ≈ −3\.2", "NuFit7 LBL appearance IO preference"),
    ("NF7", "2612.27390.pdf", 20, r"∆χ2IO−NO ≈ 5", "NuFit7 Eq. (5.1)"),
    ("NF7", "2612.27390.pdf", 21, r"∆χ2IO−NO = 2\.1", "NuFit7 Eq. (5.2)"),
    ("NF7", "2612.27390.pdf", 22, r"R = 0\.50 \[0\.25, 0\.55\]", "NuFit7 R NO"),
    ("NF7", "2612.27390.pdf", 22, r"R = 0\.33 \[0\.25, 0\.47\]", "NuFit7 R IO"),
    ("NF7", "2612.27390.pdf", 24, r"16\.5", "NuFit7 Table 4 ATM tables total"),
    ("NF7", "2612.27390.pdf", 24, r"5\.8", "NuFit7 Table 4 intrinsic"),
    ("NF7", "2612.27390.pdf", 24, r"10\.7", "NuFit7 Table 4 synergy"),
    ("NF7", "2612.27390.pdf", 26, r"∆χ2IO−NO = 5\.0", "NuFit7 Eq. (5.7) IC23"),
    ("NF7", "2612.27390.pdf", 26, r"∆χ2IO−NO = 14\.2", "NuFit7 Eq. (5.7) tables"),
    ("NF7", "2612.27390.pdf", 26, r"3\.69", "NuFit7 SK I-VI preliminary"),
    ("NF7", "2612.27390.pdf", 26, r"5\.69", "NuFit7 SK I-V table"),
    ("NF7", "2612.27390.pdf", 27, r"≈ 10\.6", "NuFit7 atmospheric contribution"),
    ("NF7", "2612.27390.pdf", 27, r"≈ 4\.6", "NuFit7 JUNO contribution"),
    ("NF7", "2612.27390.pdf", 29, r"mνe < 0\.45 eV", "NuFit7 KATRIN bound"),
    ("NF7", "2612.27390.pdf", 30, r"KamLAND-Zen", "NuFit7 KamLAND-Zen"),
    ("NF7", "2612.27390.pdf", 31, r"6\.2%", "NuFit7 relative 3σ precision"),
    ("NF7", "2612.27390.pdf", 31, r"0\.00086 eV", "NuFit7 Eq. (6.9)"),
    ("NF7", "2612.27390.pdf", 31, r"3\.8\(4\.4\)σ", "NuFit7 IO CP conservation significance"),
    ("B26", "2612.18488.pdf", 1, r"∆χ2 = 14\.1", "Beccaria Δχ² MO"),
    ("B26", "2612.18488.pdf", 1, r"3\.8σ", "Beccaria nominal significance"),
    ("B26", "2612.18488.pdf", 11, r"1\.08π", "Beccaria NO δCP"),
    ("B26", "2612.18488.pdf", 11, r"1\.54π", "Beccaria IO δCP"),
    ("B26", "2612.18488.pdf", 11, r"7\.4σ", "Beccaria IO maximal CPV exclusion"),
    ("B26", "2612.18488.pdf", 11, r"4\.3σ", "Beccaria CP conservation exclusion"),
    ("B26", "2612.18488.pdf", 13, r"0\.9%, 1%, 1\.2%", "Beccaria precision improvement"),
    ("B26", "2612.18488.pdf", 13, r"2\.5σ", "Beccaria previous MO significance"),
    ("B26", "2612.18488.pdf", 13, r"76%", "Beccaria δCP excluded fraction NO"),
    ("B26", "2612.18488.pdf", 13, r"4\.3σ", "Beccaria IO CP conservation summary"),
    ("B26", "2612.18488.pdf", 14, r"0\.546", "Beccaria Table I sin²θ23 NO"),
    ("B26", "2612.18488.pdf", 14, r"2\.506", "Beccaria Table I |Δm²31| NO"),
    ("B26", "2612.18488.pdf", 14, r"194", "Beccaria Table I δCP NO"),
    ("JUNO26", "2609.37895.pdf", 3, r"207\.2 live days", "JUNO exposure"),
    ("JUNO26", "2609.37895.pdf", 3, r"8,294", "JUNO IBD candidates"),
    ("JUNO26", "2609.37895.pdf", 3, r"0\.3036 ± 0\.0064", "JUNO sin²θ12"),
    ("JUNO26", "2609.37895.pdf", 3, r"7\.388 ± 0\.078", "JUNO Δm²21"),
    ("JUNO26", "2609.37895.pdf", 3, r"\+2\.509", "JUNO Δm²31 NO"),
    ("JUNO26", "2609.37895.pdf", 3, r"−2\.482", "JUNO Δm²31 IO"),
    ("JUNO26", "2609.37895.pdf", 3, r"10\.18", "JUNO Bayes factor"),
    ("JUNO26", "2609.37895.pdf", 4, r"first measurement of", "JUNO first measurement of Δm²31"),
    ("JUNO26", "2609.37895.pdf", 10, r"4\.86", "JUNO Δχ²"),
    ("JUNO26", "2609.37895.pdf", 10, r"0\.0197", "JUNO p-value"),
    ("JUNO26", "2609.37895.pdf", 10, r"2\.1σ", "JUNO one-sided significance"),
    ("JUNO26", "2609.37895.pdf", 10, r"2\.3σ", "JUNO two-sided significance"),
    ("ATM26", "2610.12208.pdf", 1, r"2\.44", "ATM Δm²31"),
    ("ATM26", "2610.12208.pdf", 1, r"0\.52", "ATM sin²θ23"),
    ("ATM26", "2610.12208.pdf", 1, r"2\.2% and 6\.1%", "ATM precisions"),
    ("ATM26", "2610.12208.pdf", 1, r"1\.30", "ATM δCP"),
    ("ATM26", "2610.12208.pdf", 1, r"3\.3σ", "ATM ordering significance"),
    ("ATM26", "2610.12208.pdf", 1, r"15\.1", "ATM+JUNO Δχ²"),
    ("ATM26", "2610.12208.pdf", 1, r"3\.9σ", "ATM+JUNO significance"),
    ("ATM26", "2610.12208.pdf", 7, r"1736\.8/1580", "ATM goodness of fit"),
    ("ATM26", "2610.12208.pdf", 7, r"0\.011", "ATM GOF p-value"),
    ("ATM26", "2610.12208.pdf", 7, r"29\.1", "ATM PG statistic"),
    ("ATM26", "2610.12208.pdf", 7, r"2\.2σ", "ATM PG significance"),
    ("ATM26", "2610.12208.pdf", 8, r"2\.7σ", "ATM δCP=0.3π exclusion"),
    ("ATM26", "2610.12208.pdf", 9, r"11\.0", "ATM Δχ² IO-NO"),
    ("ATM26", "2610.12208.pdf", 9, r"4\.55 × 10", "ATM pIO"),
    ("ATM26", "2610.12208.pdf", 9, r"3\.32σ", "ATM central significance"),
    ("ATM26", "2610.12208.pdf", 12, r"2\.50", "ATM+JUNO |Δm²31| NO"),
    ("ATM26", "2610.12208.pdf", 12, r"−2\.16", "ATM+JUNO |Δm²31| IO"),
    ("ATM26", "2610.12208.pdf", 12, r"−2\.16\s*\+0\.01", "ATM+JUNO |Δm²31| IO asymmetric error"),
    ("T2KNOvA25", "2510.19888.pdf", 5, r"2\.43", "T2K+NOvA Δm²32 NO"),
    ("T2KNOvA25", "2510.19888.pdf", 8, r"0\.56", "T2K+NOvA sin²θ23"),
    ("T2KNOvA25", "2510.19888.pdf", 8, r"Bayes factor of 3\.5", "T2K+NOvA octant Bayes factor"),
    ("T2KNOvA25", "2510.19888.pdf", 8, r"−0\.47π", "T2K+NOvA δCP best fit"),
    ("T2KNOvA25", "2510.19888.pdf", 8, r"−1\.38π", "T2K+NOvA δCP 3σ NO"),
    ("T2KNOvA25", "2510.19888.pdf", 8, r"−0\.92π", "T2K+NOvA δCP 3σ IO"),
    ("T2KNOvA25", "2510.19888.pdf", 8, r"1\.3 \(2\.5\)", "T2K+NOvA ordering Bayes factor"),
    ("T2KNOvA25", "2510.19888.pdf", 17, r"−0\.87π", "T2K+NOvA Table III δCP NO"),
    ("Dolan26", "2612.18576.pdf", 4, r"295 km", "Dolan Table 1 baseline T2K"),
    ("Dolan26", "2612.18576.pdf", 4, r"1300 km", "Dolan Table 1 baseline DUNE"),
    ("Dolan26", "2612.18576.pdf", 4, r"2028", "Dolan Table 1 Hyper-K first beam"),
    ("Dolan26", "2612.18576.pdf", 4, r"2031", "Dolan Table 1 DUNE first beam"),
    ("Dolan26", "2612.18576.pdf", 6, r"more than 60%", "Dolan CPV discovery fraction"),
    ("Dolan26", "2612.18576.pdf", 7, r"1 to 4 years", "Dolan DUNE MO time"),
    ("Dolan26", "2612.18576.pdf", 7, r"6–7", "Dolan δCP precision CP conserving"),
    ("Dolan26", "2612.18576.pdf", 7, r"18–20", "Dolan δCP precision maximal CPV"),
    ("Dolan26", "2612.18576.pdf", 8, r"3\.5−5%", "Dolan current systematics"),
    ("Dolan26", "2612.18576.pdf", 9, r"95%", "Dolan CP conservation exclusion"),
    ("NF6", "2410.05380.pdf", 2, r"13%, 8%, 15%, and 6%", "NuFit6 relative precision"),
    ("NF6", "2410.05380.pdf", 8, r"0\.470", "NuFit6 Table 1 sin²θ23 NO"),
    ("NF6", "2410.05380.pdf", 8, r"2\.513", "NuFit6 Table 1 Δm²3ℓ NO"),
    ("NF6", "2410.05380.pdf", 25, r"−0\.6 \(6\.1\)", "NuFit6 MO summary"),
    ("BMV02", "Barger_2002.pdf", 1, r"three independent two-fold parameter degeneracies", "BMV02 abstract degeneracies"),
    ("BMV02", "Barger_2002.pdf", 23, r"1300–2000 km", "BMV02 baseline criterion"),
    ("DUNE25", "DUNE_Science_2025.pdf", 2, r"1\.2 MW", "DUNE Phase I beam power"),
    ("DUNE25", "DUNE_Science_2025.pdf", 2, r"40 kt", "DUNE Phase II FD mass"),
]


def main():
    cache = {}
    failures = []
    for key, pdf_name, page, pattern, description in CLAIMS:
        if (pdf_name, page) not in cache:
            cache[(pdf_name, page)] = page_text(pdf_name, page)
        ok = re.search(pattern, cache[(pdf_name, page)], re.IGNORECASE) is not None
        status = "PASS" if ok else "FAIL"
        print(f"{status} [{key} p.{page}] {description}")
        if not ok:
            failures.append((key, pdf_name, page, pattern, description))
    print(f"\n{len(CLAIMS) - len(failures)}/{len(CLAIMS)} claims verified")
    if failures:
        print("\nFailed claims:")
        for item in failures:
            print(item)
        sys.exit(1)


if __name__ == "__main__":
    main()
