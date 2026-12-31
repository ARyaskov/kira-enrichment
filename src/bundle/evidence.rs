use super::*;

const TESTED: &str = "gene_id gene_name status statistic log2_fold_change mean_group mean_reference pct_group pct_reference p_value p_adjusted neg_log10_p neg_log10_p_adjusted ora_eligible gsea_eligible selected_for_display z_score u_statistic auroc pvalue_method";
fn rows(
    dir: &Path,
    artifact: &Artifact,
    file: &str,
    header: &str,
    mut f: impl FnMut(&csv::StringRecord, usize) -> Result<()>,
) -> Result<()> {
    let path = dir.join(file);
    artifact::parse(&path, &artifact.sha256, artifact::MAX_ARTIFACT, |source| {
        let mut r = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(source);
        let err = |e| invalid(format!("{file}: {e}"));
        if !r
            .headers()
            .map_err(err)?
            .iter()
            .eq(header.split_whitespace())
        {
            return Err(invalid(format!(
                "{file}: invalid or duplicate columns, expected {header}"
            )));
        }
        let mut row = csv::StringRecord::new();
        let mut number = 2;
        while r.read_record(&mut row).map_err(err)? {
            f(&row, number).map_err(|e| invalid(format!("{file}: row {number}: {e}")))?;
            number += 1;
        }
        Ok(())
    })
}
fn number(s: &str) -> Result<Option<f64>> {
    if s.is_empty() {
        return Ok(None);
    }
    let v = s
        .parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| invalid(format!("invalid finite number {s:?}")))?;
    Ok(Some(v))
}
fn flag(s: &str) -> Result<bool> {
    s.parse()
        .map_err(|_| invalid(format!("invalid boolean {s:?}")))
}
fn probability(p: &str, neg: &str) -> Result<Option<f64>> {
    let (p, neg) = (number(p)?, number(neg)?);
    match (p, neg) {
        (None, None) => Ok(None),
        (Some(0.), None) => Ok(Some(f64::NEG_INFINITY)),
        (Some(v), Some(n)) if (0.0..=1.0).contains(&v) && n >= 0. => {
            let log = -n * std::f64::consts::LN_10;
            require(
                log.is_finite()
                    && ((v > 0. && (v.ln() - log).abs() <= 1e-9)
                        || ((log.exp() - v).abs() <= f64::from_bits(1) && v < f64::MIN_POSITIVE)),
                "inconsistent probability and negative log10",
            )?;
            Ok(Some(log))
        }
        _ => Err(invalid("missing or invalid probability representation")),
    }
}

fn check_metadata(m: &Value, id: &str) -> Result<()> {
    let keys = m["group_by"]
        .as_array()
        .ok_or_else(|| invalid("missing group_by"))?;
    require(
        !keys.is_empty()
            && keys
                .iter()
                .all(|s| s.as_str().is_some_and(|s| !s.is_empty())),
        "invalid group_by",
    )?;
    let mut labels = BTreeSet::new();
    for (key, n) in [("group", "n_group"), ("reference", "n_reference")] {
        let kind = m[key]["kind"].as_str();
        require(
            matches!(kind, Some("group" | "pool")) || (key == "reference" && kind == Some("rest")),
            "invalid group kind",
        )?;
        let members = m[key]["members"]
            .as_array()
            .ok_or_else(|| invalid("missing group members"))?;
        require(
            !members.is_empty() && (kind != Some("group") || members.len() == 1),
            "invalid group members",
        )?;
        let mut size = 0u64;
        for member in members {
            let row = member["labels"]
                .as_array()
                .ok_or_else(|| invalid("missing group labels"))?;
            require(
                row.len() == keys.len()
                    && row.iter().all(Value::is_string)
                    && labels.insert(member["labels"].to_string()),
                "duplicate or malformed group labels",
            )?;
            size = size
                .checked_add(
                    member["size"]
                        .as_u64()
                        .filter(|&s| s > 0)
                        .ok_or_else(|| invalid("invalid group size"))?,
                )
                .ok_or_else(|| invalid("group size overflow"))?;
        }
        require(m[n] == size, "contradictory group sizes")?;
    }
    let score = match m["method"].as_str() {
        Some("welch") => "welch_t",
        Some("wilcoxon") => "wilcoxon_z",
        _ => return Err(invalid("unsupported method")),
    };
    require(
        m["id"] == id
            && m["complete"] == true
            && m["orientation"] == "group_minus_reference"
            && m["score_definition"] == score,
        "incomplete contrast or inconsistent orientation or signed score definition",
    )?;
    require(
        matches!(
            m["kind"].as_str(),
            Some("pairwise" | "pooled" | "one_vs_rest")
        ) && matches!(
            m["alternative"].as_str(),
            Some("greater" | "less" | "two_sided")
        ) && matches!(m["adjustment"].as_str(), Some("bh" | "bonferroni" | "none"))
            && matches!(
                m["family_policy"].as_str(),
                Some("defined_tests" | "all_genes")
            ),
        "invalid contrast method or testing policy",
    )?;
    require(
        m["assay"].as_str().is_some_and(|s| !s.is_empty())
            && m.get("layer").is_some_and(|v| v.is_null() || v.is_string())
            && matches!(
                m["scale"]["kind"].as_str(),
                Some(
                    "raw_integer_counts"
                        | "raw_real_counts"
                        | "library_size_normalized"
                        | "log1p_normalized"
                        | "other_transformed"
                )
            )
            && (m["scale"]["kind"] != "log1p_normalized"
                || m["scale"]["log_base"].as_f64().is_some_and(|x| x > 1.))
            && (m["scale"]["scale_factor"].is_null()
                || m["scale"]["scale_factor"].as_f64().is_some_and(|x| x > 0.))
            && m["display_selection"].is_object()
            && m["eligibility_policy"]["ora"] == "defined_ok_p_value"
            && m["eligibility_policy"]["gsea"] == "defined_ok_p_value_and_finite_signed_statistic",
        "missing assay, scale, display or eligibility policy",
    )
}

struct Entry {
    gene: Option<GeneId>,
    ora: bool,
    gsea: bool,
    score: Option<f64>,
    in_union: bool,
    ranked: bool,
}
impl<M: AsRef<[GeneId]>> Reader<'_, M> {
    pub(super) fn read_evidence(&self, dir: &Path, contrast: &Contrast, ns: &str) -> Result<Data> {
        let id = &contrast.id;
        let paths = &contrast.artifacts;
        let m: Value = artifact::parse(
            &dir.join(FILES[4]),
            &paths[FILES[4]].sha256,
            64 * 1024 * 1024,
            |source| {
                serde_json::from_reader(source)
                    .map_err(|error| invalid(format!("{}: {error}", FILES[4])))
            },
        )?;
        check_metadata(&m, id).map_err(|e| invalid(format!("contrast_metadata.json: {e}")))?;
        let mut entries = BTreeMap::<String, Entry>::new();
        let mut seen = BTreeSet::new();
        let mut mapping = MappingCounts::default();
        let mut first_error = None;
        let mut expected = BTreeMap::new();
        let mut totals = [BTreeMap::<String, usize>::new(), BTreeMap::new()];
        let mut candidates = Vec::new();
        let mut selected = 0usize;
        let mut log_family = vec![];
        let mut adjusted_family = vec![];
        rows(dir, &paths[FILES[0]], FILES[0], TESTED, |r, line| {
            require(
                entries.len() < self.maximum_tested,
                "contrast exceeds input dimensions",
            )?;
            let key = &r[0];
            require(
                !key.is_empty()
                    && key.trim() == key
                    && !key.chars().any(char::is_control)
                    && !entries.contains_key(key),
                "empty or duplicate gene_id",
            )?;
            let status = &r[2];
            require(
                matches!(
                    status,
                    "ok" | "zero_variance" | "invalid_input" | "insufficient_observations"
                ),
                "unsupported test status",
            )?;
            let score = number(&r[3])?;
            let effect = number(&r[4])?;
            for i in 5..=6 {
                number(&r[i])?;
            }
            for i in [7, 8, 18] {
                require(
                    number(&r[i])?.is_none_or(|v| (0.0..=1.0).contains(&v)),
                    "invalid fraction",
                )?;
            }
            let z = number(&r[16])?;
            let u = number(&r[17])?;
            if m["method"] == "wilcoxon" {
                require(
                    matches!(&r[19], "" | "asymptotic" | "exact" | "permutation"),
                    "invalid pvalue_method",
                )?;
                if let (Some(u), Some(auc)) = (u, number(&r[18])?) {
                    let pairs = m["n_group"].as_f64().unwrap() * m["n_reference"].as_f64().unwrap();
                    require(
                        (auc - u / pairs).abs() <= 1e-12
                            && score.is_none_or(|s| s * (u - pairs / 2.) >= 0.),
                        "inconsistent Wilcoxon AUROC or orientation",
                    )?;
                }
                require(
                    score == z
                        && u.is_none_or(|v| {
                            v >= 0.
                                && v <= m["n_group"].as_f64().unwrap()
                                    * m["n_reference"].as_f64().unwrap()
                        }),
                    "invalid Wilcoxon statistic",
                )?;
            } else {
                require(
                    z.is_none() && u.is_none() && r[18].is_empty() && r[19].is_empty(),
                    "unexpected Wilcoxon evidence for Welch",
                )?;
            }
            if m["method"] == "welch"
                && let (Some(s), Some(a), Some(b)) = (score, number(&r[5])?, number(&r[6])?)
            {
                require(s * (a - b) >= 0., "inconsistent Welch orientation")?;
            }
            let p = probability(&r[9], &r[11])?;
            let adjusted = probability(&r[10], &r[12])?;
            if m["method"] == "wilcoxon" && p.is_some() {
                require(
                    !r[19].is_empty() && u.is_some() && !r[18].is_empty(),
                    "missing Wilcoxon test evidence",
                )?;
            }
            require(
                p.zip(adjusted).is_none_or(|(raw, adj)| raw <= adj + 1e-9),
                "adjusted probability below raw probability",
            )?;
            require(
                status == "ok" || (p.is_none() && score.is_none()),
                "failed test has numerical evidence",
            )?;
            require(
                adjusted.is_none() || p.is_some(),
                "adjustment without raw evidence",
            )?;
            let ora = flag(&r[13])?;
            let gsea = flag(&r[14])?;
            selected += usize::from(flag(&r[15])?);
            require(
                ora == (status == "ok" && p.is_some()) && gsea == (ora && score.is_some()),
                "inconsistent eligibility flags",
            )?;
            for (index, (method, eligible)) in
                [("ora", ora), ("gsea", gsea)].into_iter().enumerate()
            {
                if !eligible {
                    let reason = if status != "ok" {
                        status
                    } else if p.is_none() {
                        "undefined_p_value"
                    } else {
                        "unavailable_signed_statistic"
                    };
                    expected.insert((key.to_string(), method.to_string()), reason.to_string());
                    *totals[index].entry(reason.to_string()).or_default() += 1;
                }
            }
            let mut gene = None;
            if let Some(log) = p {
                log_family.push(log);
                adjusted_family.push(adjusted);
                let problem = match self.db.resolve(ns, key) {
                    Mapping::Unmapped => {
                        mapping.unmapped += 1;
                        Some("unmapped")
                    }
                    Mapping::Ambiguous(_) => {
                        mapping.ambiguous += 1;
                        Some("ambiguous")
                    }
                    Mapping::Mapped(g) if !seen.insert(g) => {
                        mapping.duplicate_mappings += 1;
                        Some("many-to-one")
                    }
                    Mapping::Mapped(g) => {
                        mapping.mapped += 1;
                        mapping.unannotated += usize::from(self.db.postings(g).is_empty());
                        gene = Some(g);
                        candidates.push(Candidate {
                            id: g,
                            effect,
                            // Preserve equality with a representable inclusive threshold.
                            // Underflow still uses the finite high-precision log.
                            adjusted: match number(&r[10])? {
                                Some(v) if v.is_normal() => Some(v.ln()),
                                _ => adjusted,
                            },
                        });
                        None
                    }
                };
                if let Some(problem) = problem {
                    first_error.get_or_insert_with(|| {
                        format!("row {line}: {problem} {ns} identifier {key:?}")
                    });
                }
            }
            entries.insert(
                key.into(),
                Entry {
                    gene,
                    ora,
                    gsea,
                    score,
                    in_union: false,
                    ranked: false,
                },
            );
            Ok(())
        })?;
        if let Some(error) = first_error {
            return Err(invalid(format!(
                "{}: {error}, check database catalog and aliases: {}",
                FILES[0],
                json!(mapping)
            )));
        }
        require(!entries.is_empty(), "empty all_tested_genes.tsv")?;
        rows(
            dir,
            &paths[FILES[1]],
            FILES[1],
            "gene_id ora_eligible gsea_eligible",
            |r, _| {
                let e = entries
                    .get_mut(&r[0])
                    .ok_or_else(|| invalid("unknown universe gene"))?;
                require(
                    !e.in_union
                        && (e.ora || e.gsea)
                        && e.ora == flag(&r[1])?
                        && e.gsea == flag(&r[2])?,
                    "duplicate or inconsistent universe gene",
                )?;
                e.in_union = true;
                Ok(())
            },
        )?;
        let mut ranking = vec![];
        let mut previous: Option<(String, f64)> = None;
        let mut tied_adjacent_ranks = 0;
        rows(dir, &paths[FILES[2]], FILES[2], "gene_id score", |r, _| {
            let e = entries
                .get_mut(&r[0])
                .ok_or_else(|| invalid("unknown ranked gene"))?;
            let score = number(&r[1])?.ok_or_else(|| invalid("missing score"))?;
            require(
                !e.ranked && e.gsea && e.score == Some(score),
                "duplicate, ineligible or inconsistent signed ranking",
            )?;
            if let Some((key, last)) = &previous {
                require(
                    *last > score || (*last == score && key.as_str() < &r[0]),
                    "incorrect ranking order",
                )?;
                tied_adjacent_ranks += usize::from(*last == score);
            }
            ranking.push((e.gene.ok_or_else(|| invalid("missing mapped rank"))?, score));
            previous = Some((r[0].into(), score));
            e.ranked = true;
            Ok(())
        })?;
        require(
            entries
                .values()
                .all(|e| e.in_union == (e.ora || e.gsea) && e.ranked == e.gsea),
            "incomplete gene_universe.tsv or ranked_genes.tsv",
        )?;
        rows(
            dir,
            &paths[FILES[3]],
            FILES[3],
            "gene_id method stage reason",
            |r, _| {
                let reason = expected
                    .remove(&(r[0].into(), r[1].into()))
                    .ok_or_else(|| invalid("duplicate or unexpected exclusion"))?;
                require(
                    &r[2] == "eligibility" && r[3] == reason,
                    "incorrect exclusion reason or stage",
                )
            },
        )?;
        require(
            expected.is_empty() && m["exclusions"] == json!({"ora":totals[0],"gsea":totals[1]}),
            "inconsistent excluded_genes.tsv or exclusion counts",
        )?;
        let valid = candidates.len();
        let denominator = if m["family_policy"] == "all_genes" {
            entries.len()
        } else {
            valid
        };
        if self.strict {
            // A neutral placeholder adds to the denominator without changing defined ranks.
            log_family.resize(denominator, 0.);
            crate::stats::adjust(&mut log_family, m["adjustment"].as_str().unwrap().parse()?)?;
            for (expected, actual) in log_family.iter().zip(adjusted_family) {
                require(
                    actual.is_none_or(|x| x == *expected || (x - *expected).abs() <= 1e-9),
                    "adjusted log probability disagrees with the declared family",
                )?;
            }
        }
        for (key, n) in [
            ("attempted_tests", entries.len()),
            ("valid_tests", valid),
            ("adjustment_denominator", denominator),
            ("ora_eligible", valid),
            ("gsea_eligible", ranking.len()),
            ("selected_for_display", selected),
        ] {
            if m["counts"][key] != n {
                return Err(invalid(format!(
                    "contrast_metadata.json: inconsistent count {key}"
                )));
            }
        }
        let unavailable = if ranking.is_empty() {
            Some("no_eligible_genes")
        } else if ranking.len() < 2 {
            Some("insufficient_eligible_genes")
        } else if tied_adjacent_ranks + 1 == ranking.len() {
            Some("constant_ranking")
        } else {
            None
        };
        for (method, reason) in [
            ("ora", (valid == 0).then_some("no_eligible_genes")),
            ("gsea", unavailable),
        ] {
            let a = &m["availability"][method];
            require(
                a["available"] == reason.is_none() && a.get("reason") == Some(&json!(reason)),
                "inconsistent method availability or constant ranking",
            )?;
        }
        Ok(Data {
            audit: Audit {
                metadata: m,
                mapping,
                tied_adjacent_ranks,
            },
            ora: candidates,
            ranking,
        })
    }
}
