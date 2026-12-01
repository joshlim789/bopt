# NLSY extraction spec — two extracts, merged

**Cohort: NLSY79 Children and Young Adults, plus a matching NLSY79 mother extract.**
Not NLSY97. NLSY97 respondents are the youths themselves (born 1980–84, ages
12–17 in 1997); there is no mother–child linkage and no child assessment
battery, so the Feldman & Reiter design cannot be built from it.

NLS Investigator cannot return mother-level and child-level variables in one
extract. Pull two, then merge:

| | Extract A | Extract B |
|---|---|---|
| Cohort | NLSY79 Children and Young Adults | NLSY79 (main) |
| Unit | child | mother |
| Key | `C00001.00` child ID, `C00002.00` mother ID | `R00001.00` respondent ID |

Merge on `C00002.00 == R00001.00`. Both become `momid` in `01_construct_nlsy.R`.

Access is free and public — register at nlsinfo.org, no data use agreement.
That is a real advantage over MIMIC: the extract, and therefore every number in
the applied section, is reproducible by a referee.

---

## Extract A — child / young adult

| Construct | Search term | Expected qname |
|---|---|---|
| Child ID | (auto-included) | `C0000100` |
| Mother ID | (auto-included) | `C0000200` |
| PIAT math, raw | `PIAT MATH` | `MATH{yyyy}` |
| PIAT math, percentile | `PIAT MATH` | `MATHP{yyyy}` |
| PIAT math, standard | `PIAT MATH` | `MATHZ{yyyy}` |
| Child date of birth | `CHILD DATE OF BIRTH` | `C0005300` / `C0005400` (mo/yr) |
| Sex of child | `SEX OF CHILD` | `C0005700` |
| Birth weight | `BIRTH WEIGHT` | — |
| Weeks premature | `WEEKS PREMATURE` | — |
| Breastfed, duration | `BREASTFED` | — |
| Child care / daycare | `CHILD CARE` | — |

Take **all** PIAT math years the Investigator offers, not one. Children are
assessed repeatedly and the assessment year has to be chosen per child
(see below); you cannot make that choice before seeing the data.

## Extract B — mother

| Construct | Search term | Expected qname |
|---|---|---|
| Respondent ID | (auto-included) | `R0000100` |
| AFQT | `AFQT` | `R0618301` (AFQT-2, 1989 revision) and the 2006 revision |
| Mother date of birth | `DATE OF BIRTH` | `R0000500` / `R0000600` (mo/yr) |
| Highest grade completed | `HGC` | `HGC_{yyyy}` |
| Race / ethnicity | `SAMPLE_RACE` | `R0214700` |
| Total net family income | `TNFI` | `TNFI_TRUNC_{yyyy}` |

Pull AFQT in **both** available versions. Feldman and Reiter do not
say which they used, and AFQT-2 / AFQT-3 / the 2006 revision are not
interchangeable. Carrying both lets us report sensitivity rather than guess.

Pull TNFI for a **range** of years, not one. Income in survey year *t* refers to
calendar year *t−1*, so the survey year that matters is child-specific.

---

## Derived quantities

| Target | Construction |
|---|---|
| Treatment `W` | `1{income at birth > q_0.75}` |
| Mother's age at birth | child DOB − mother DOB |
| Any college | `HGC >= 13` |
| Breastfed | `> 24 weeks` |
| Premature | weeks premature `> 0` |

---

## Missing-value codes — the part that matters

NLSY reserves five negative codes. They are **not** interchangeable and
collapsing them is the mistake that would invalidate the whole section:

| Code | Meaning | Treat as |
|---|---|---|
| `-1` | Refusal | **missing** — item nonresponse |
| `-2` | Don't know | **missing** — item nonresponse |
| `-3` | Invalid skip | **missing** — should have been answered |
| `-4` | Valid skip | **not missing** — structurally inapplicable |
| `-5` | Noninterview | unit nonresponse — usually drop |

BLS reports that of the missing-data categories, roughly half are don't-knows
and half are invalid skips.

This is exactly the distinction that the MIMIC and SEER searches kept failing
on. An EHR that records no vasopressor order cannot tell "not given" from "not
recorded," so the missingness indicator is destroyed at the source. NLSY
preserves *why* a value is absent in the code itself, which is what makes the
treatment indicator genuinely, observably missing — the regime BOPiT is built
for. Worth stating plainly in the applied section.

---

## Open questions the extract will settle

1. **How much does the complete-case restriction discard?** F&R take "all
   children with completely observed covariates and outcomes." This
   determines how much the analysis gains from imputation. Computed by `01_construct_nlsy.R`.
2. **Where does the income topcode sit relative to the 75th percentile?** The
   treatment is a top-quartile indicator, so a topcode near the cut distorts the
   treatment definition directly. F&R do not mention this.
3. **Is the ~20% missing treatment true item nonresponse?** That is, `-1`/`-2`
   on income, rather than bracketed or topcoded reporting. Only `-1`/`-2`/`-3`
   support the MAR story.
4. **Which PIAT year per child?** Needs a rule — first valid assessment, or
   assessment nearest a target age. Whatever we pick has to be stated.
