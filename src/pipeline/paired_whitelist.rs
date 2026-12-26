//! Supplementary whitelist for *directions* of existing barcode pairs.
//! Weak endpoints never enter the core edit-distance index or the cell graph.
use super::*;

const MIN_READS: usize = 20;
const MIN_UMIS: usize = 10;
type Pair = (String, String); // Normalized 5' then 3', not sorted.

#[derive(Default)]
pub(super) struct PairedWhitelist {
    weak5: HashMap<String, String>,
    weak3: HashMap<String, String>,
    support: HashMap<Pair, usize>,
    umis: Option<UmiSpill>,
    // Only for optional per-read diagnostics. Positions, not read names, define order.
    debug: Option<RowSpool<(usize, CorrectedRead)>>,
}

fn opposite_candidates(
    opposite: &[String],
    to_3p: bool,
    full: &HashSet<String>,
    counts: &HashMap<String, usize>,
    core: &[String],
) -> HashMap<String, String> {
    let mut weak = HashMap::default();
    for barcode in opposite {
        let id = if to_3p {
            strip_fixed_5p(barcode)
        } else {
            revcomp_upper(&strip_fixed_3p(barcode))
        };
        if id.len() != 20 || !canonical(&id) {
            continue;
        }
        let bases = if to_3p {
            reverse_complement(&id)
        } else {
            id.clone()
        };
        let fixed = if to_3p { "GCTACC" } else { "CCTTCC" };
        let bc = format!("{}{fixed}{}", &bases[..10], &bases[10..]);
        if counts.get(&bc).copied().unwrap_or(0) >= MIN_READS
            && full.contains(&bc)
            && core.binary_search(&bc).is_err()
        {
            weak.insert(bc, id);
        }
    }
    weak
}

fn canonical(seq: &str) -> bool {
    seq.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T'))
}

fn valid_structure(row: &PutativeRow, len: usize, config: &PipelineConfig) -> bool {
    row.putative_bc_min_qs.is_some_and(|q| q >= config.min_q)
        && row.putative_bc_min_qs_5p.is_some_and(|q| q >= config.min_q)
        && row.umi_fixed_locs.is_some()
        && row.umi_fixed_locs_5p.is_some()
        && row.putative_umi.len() == 15
        && row.putative_umi_5p.len() == 15
        && canonical(&row.putative_umi)
        && canonical(&row.putative_umi_5p)
        && umi_a_ratio(&row.putative_umi) <= config.drop_umi_a_ratio_gt
        && cdna_trim_bounds(row, len, true, true).is_some()
}

impl PairedWhitelist {
    pub(super) fn new(
        core3: &[String],
        core5: &[String],
        full3: &HashSet<String>,
        full5: &HashSet<String>,
        raw3: &HashMap<String, usize>,
        raw5: &HashMap<String, usize>,
    ) -> Self {
        Self {
            weak3: opposite_candidates(core5, true, full3, raw3, core3),
            weak5: opposite_candidates(core3, false, full5, raw5, core5),
            ..Self::default()
        }
    }

    pub(super) fn prepare(
        &mut self,
        scratch: &Path,
        config: &PipelineConfig,
        core3: &BarcodeIndex,
        core5: &BarcodeIndex,
    ) -> Result<()> {
        // A failed core correction can mean a tie. Never override one.
        self.weak3
            .retain(|bc, _| !core3.has_match(bc, config.max_ed));
        self.weak5
            .retain(|bc, _| !core5.has_match(bc, config.max_ed));
        if !self.weak3.is_empty() && !self.weak5.is_empty() {
            self.umis = Some(UmiSpill::new(scratch)?);
            if config.save_intermediate || config.save_correction_maps {
                self.debug = Some(RowSpool::new(scratch)?);
            }
        }
        Ok(())
    }

    // Called only when both original corrections failed. The row is spooled in
    // FASTQ order, but cannot influence either pair cutoff or graph clustering.
    pub(super) fn observe(
        &mut self,
        row: &PutativeRow,
        len: usize,
        ordinal: usize,
        config: &PipelineConfig,
    ) -> Result<Option<CorrectedRead>> {
        let Some(umis) = &mut self.umis else {
            return Ok(None);
        };
        let Some(id5) = self.weak5.get(&row.putative_bc_5p) else {
            return Ok(None);
        };
        let Some(id3) = self.weak3.get(&row.putative_bc) else {
            return Ok(None);
        };
        if !valid_structure(row, len, config) {
            return Ok(None);
        }
        let pair = (id5.clone(), id3.clone());
        umis.insert(
            &pair,
            format!("{}|{}", row.putative_umi_5p, row.putative_umi),
        )?;
        *self.support.entry(pair).or_default() += 1;
        let candidate = CorrectedRead {
            read_id: row.read_id.clone(),
            putative_umi: row.putative_umi.clone(),
            putative_umi_5p: row.putative_umi_5p.clone(),
            bc3_corrected: row.putative_bc.clone(),
            bc5_corrected: row.putative_bc_5p.clone(),
        };
        if let Some(debug) = &mut self.debug {
            debug.push(&(ordinal, candidate.clone()))?;
        }
        Ok(Some(candidate))
    }

    pub(super) fn provisional(&self, row: &CorrectedRead) -> bool {
        // weak5 is disjoint from every possible result of core correction.
        !self.support.is_empty() && self.weak5.contains_key(&row.bc5_corrected)
    }

    pub(super) fn finish(
        mut self,
        config: &PipelineConfig,
        core_pairs: &[PairCount],
        groups: &HashMap<String, String>,
        stats: &mut BarcodeValidityStats,
        trimmed: &mut TrimmedBarcodeUniques,
    ) -> Result<HashSet<Pair>> {
        let umis = self
            .umis
            .take()
            .map(UmiSpill::finish)
            .transpose()?
            .unwrap_or_default();
        let mut selected = HashSet::default();
        let mut low_reads = 0;
        let mut low_umis = 0;
        let mut rescued = 0;
        // The sample-wide quantile was already applied to the core edge.
        // Do not impose that edge's total depth on its weaker orientation.
        let min_reads = MIN_READS.max(config.pair_min.unwrap_or(config.auto_pair_min_floor));
        let mut table = WriterBuilder::new()
            .delimiter(b'\t')
            .from_path(config.out_dir.join("whitelist_pairs.tsv"))?;
        table.write_record([
            "BC5n",
            "BC3n",
            "support_reads",
            "support_umis",
            "core_pair_reads",
            "cell_id",
        ])?;
        // The only possible core direction is the reverse of a weak pair.
        // One retained edge alone must suffice to pass the cell's minimum,
        // so adding these rows cannot promote a previously filtered cell.
        for edge in core_pairs {
            let (Some(cell5), Some(cell3)) = (groups.get(&edge.bc5n), groups.get(&edge.bc3n))
            else {
                continue;
            };
            if cell5 != cell3 || edge.support_reads < config.min_reads_per_cell {
                continue;
            }
            for (a, b) in [(&edge.bc5n, &edge.bc3n), (&edge.bc3n, &edge.bc5n)] {
                let key = (a.clone(), b.clone());
                let Some(&n) = self.support.get(&key) else {
                    continue;
                };
                let u = umis.get(&key).copied().unwrap_or(0);
                if n < min_reads {
                    low_reads += 1;
                    continue;
                }
                if u < MIN_UMIS {
                    low_umis += 1;
                    continue;
                }
                table.serialize((a, b, n, u, edge.support_reads, cell5))?;
                selected.insert(key);
                rescued += n;
            }
        }
        table.flush()?;
        let candidates = self.support.values().sum::<usize>();
        let candidate_pairs = self.support.len();
        let rejected = self
            .support
            .into_keys()
            .filter(|pair| !selected.contains(pair))
            .collect();
        if rescued > 0 {
            if let Some(debug) = &mut self.debug {
                for name in [
                    "correction_map_3p.tsv",
                    "correction_map_5p.tsv",
                    "BC_corrected.csv",
                ] {
                    if name != "BC_corrected.csv" || config.save_intermediate {
                        update_debug(&config.out_dir, name, debug, &selected)?;
                    }
                }
            }
        }
        // Both IDs were already present on the opposite end. Only the
        // per-end unique counts grow. The normalized union stays frozen.
        trimmed.unique_bc5_20bp += selected
            .iter()
            .map(|(a, _)| a)
            .collect::<HashSet<_>>()
            .len();
        trimmed.unique_bc3_20bp_rc += selected
            .iter()
            .map(|(_, b)| b)
            .collect::<HashSet<_>>()
            .len();
        let core_any = stats.valid_any_n;
        *stats = summarize_barcode_validity(
            stats.neither_n - rescued,
            stats.only_3p_n,
            stats.only_5p_n,
            stats.both_n + rescued,
        );
        let mut summary = WriterBuilder::new()
            .delimiter(b'\t')
            .from_path(config.out_dir.join("whitelist_rescue.tsv"))?;
        summary.write_record([
            "total_rows",
            "core_valid_any_n",
            "rescued_reads",
            "valid_any_n",
            "candidate_pairs",
            "candidate_reads",
            "accepted_pairs",
            "min_reads",
            "min_umis",
            "weak_3p",
            "weak_5p",
            "no_eligible_core_pair",
            "below_read_min",
            "below_umi_min",
        ])?;
        summary.serialize((
            stats.total_rows,
            core_any,
            rescued,
            stats.valid_any_n,
            candidate_pairs,
            candidates,
            selected.len(),
            min_reads,
            MIN_UMIS,
            self.weak3.len(),
            self.weak5.len(),
            candidate_pairs - selected.len() - low_reads - low_umis,
            low_reads,
            low_umis,
        ))?;
        summary.flush()?;
        println!("[Flora] Paired whitelist: {}/{} directions accepted, {rescued} reads added, core Any {core_any}, final Any {}",
                 selected.len(), candidate_pairs, stats.valid_any_n);
        Ok(rejected)
    }
}

// Debug maps are optional. Only rewrite them if at least one direction won.
// Replay a sparse ordinal journal instead of keeping per-read mappings in RAM.
fn update_debug(
    dir: &Path,
    name: &str,
    journal: &mut RowSpool<(usize, CorrectedRead)>,
    selected: &HashSet<Pair>,
) -> Result<()> {
    let path = dir.join(name);
    let mut source = csv::Reader::from_path(&path)?;
    let temp = tempfile::NamedTempFile::new_in(dir)?;
    temp.as_file()
        .set_permissions(fs::metadata(&path)?.permissions())?;
    let mut out = csv::Writer::from_writer(temp);
    out.write_record(source.headers()?)?;
    let mut edits = journal.reader()?;
    let mut next = edits.next().transpose()?;
    for (i, record) in source.byte_records().enumerate() {
        let record = record?;
        if next.as_ref().is_some_and(|(index, _)| *index == i) {
            let (_, row) = next.take().unwrap();
            next = edits.next().transpose()?;
            anyhow::ensure!(
                record.get(0) == Some(row.read_id.as_bytes()),
                "unexpected read order in {name}"
            );
            let id5 = strip_fixed_5p(&row.bc5_corrected);
            let id3 = revcomp_upper(&strip_fixed_3p(&row.bc3_corrected));
            if selected.contains(&(id5, id3)) {
                if name == "BC_corrected.csv" {
                    write_corrected_row(&mut out, &row)?;
                } else {
                    let input = PutativeRow {
                        read_id: row.read_id.clone(),
                        putative_bc: row.bc3_corrected.clone(),
                        putative_bc_5p: row.bc5_corrected.clone(),
                        ..Default::default()
                    };
                    write_correction_map_row(
                        &mut out,
                        name == "correction_map_3p.tsv",
                        &input,
                        &row,
                    )?;
                }
                continue;
            }
        }
        out.write_byte_record(&record)?;
    }
    anyhow::ensure!(next.is_none(), "incomplete debug file {name}");
    out.into_inner()?.persist(path)?;
    Ok(())
}
