use crate::{
    AlleleConstruction, AlternateAllele, Contig, Error, GenotypeAllele, GenotypeColumn, Result,
    VariantCall, VariantSource, VariantType, VcfDocument,
};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs;
use std::path::Path;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Strand {
    Forward,
    Reverse,
}

impl Strand {
    fn from_gfa(value: &str) -> Result<Self> {
        match value {
            "+" => Ok(Self::Forward),
            "-" => Ok(Self::Reverse),
            other => Err(Error::invalid_gfa(format!(
                "unsupported GFA orientation '{other}'"
            ))),
        }
    }

    fn from_step_suffix(value: char) -> Result<Self> {
        match value {
            '+' => Ok(Self::Forward),
            '-' => Ok(Self::Reverse),
            other => Err(Error::invalid_gfa(format!(
                "unsupported path step orientation '{other}'"
            ))),
        }
    }

    fn flip(self) -> Self {
        match self {
            Self::Forward => Self::Reverse,
            Self::Reverse => Self::Forward,
        }
    }

    fn token_prefix(self) -> char {
        match self {
            Self::Forward => '>',
            Self::Reverse => '<',
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Step {
    pub segment: String,
    pub strand: Strand,
}

impl Step {
    fn new(segment: impl Into<String>, strand: Strand) -> Self {
        Self {
            segment: segment.into(),
            strand,
        }
    }

    fn reverse(&self) -> Self {
        Self {
            segment: self.segment.clone(),
            strand: self.strand.flip(),
        }
    }

    pub fn token(&self) -> String {
        format!("{}{}", self.strand.token_prefix(), self.segment)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SegmentRecord {
    pub name: String,
    pub sequence: String,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct LinkRecord {
    pub source: Step,
    pub target: Step,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PathRecord {
    pub name: String,
    pub sample: String,
    pub steps: Vec<Step>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct NativeGfa {
    pub segments: Vec<SegmentRecord>,
    pub links: Vec<LinkRecord>,
    pub paths: Vec<PathRecord>,
    /// Index of each segment in `segments`, by name.
    segment_index: HashMap<String, usize>,
    /// Treat an all-N path stretch between two matches as missing data, not a deletion.
    n_gaps_as_missing: bool,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlubbleSite {
    pub id: String,
    pub parent_id: Option<String>,
    pub level: usize,
    pub reference_start_step: usize,
    pub reference_end_step: usize,
    pub start: Step,
    pub end: Step,
    pub is_leaf: bool,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlubbleDecomposition {
    pub reference_path: String,
    pub reference_path_index: usize,
    pub sites: Vec<FlubbleSite>,
}

impl FlubbleDecomposition {
    pub fn leaf_sites_bottom_up(&self) -> Vec<&FlubbleSite> {
        let mut sites = self
            .sites
            .iter()
            .filter(|site| site.is_leaf)
            .collect::<Vec<_>>();
        sites.sort_by_key(|site| {
            (
                site.reference_end_step - site.reference_start_step,
                site.reference_start_step,
                site.reference_end_step,
            )
        });
        sites
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlubbleCandidate {
    pub id: u64,
    pub class_id: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FlubbleBoundary {
    pub open_edge: u64,
    pub close_edge: u64,
}

impl FlubbleBoundary {
    fn ordered(left: u64, right: u64) -> Self {
        if left < right {
            Self {
                open_edge: left,
                close_edge: right,
            }
        } else {
            Self {
                open_edge: right,
                close_edge: left,
            }
        }
    }
}

/// Rust port of `PovuLean.Algorithms.Flubble.detectStack`.
///
/// The Lean detector consumes an already-certified candidate stack and cycle
/// class assignment. This function mirrors that semantic boundary exactly: it
/// does not discover the stack or classes, it only applies the canonical
/// close-after-gap rule and deduplicates boundaries while preserving the Lean
/// membership semantics.
pub fn detect_flubble_stack(stack: &[FlubbleCandidate]) -> Vec<FlubbleBoundary> {
    let mut raw = Vec::new();
    for left_idx in 0..stack.len() {
        let left = &stack[left_idx];
        let rest = &stack[left_idx + 1..];
        if rest.is_empty() {
            continue;
        }
        if rest[0].class_id == left.class_id {
            continue;
        }
        if let Some(right) = rest
            .iter()
            .skip(1)
            .find(|candidate| candidate.class_id == left.class_id)
        {
            raw.push(FlubbleBoundary::ordered(left.id, right.id));
        }
    }

    let mut seen = HashSet::new();
    let mut unique = Vec::new();
    for boundary in raw {
        if seen.insert((boundary.open_edge, boundary.close_edge)) {
            unique.push(boundary);
        }
    }
    unique
}

pub fn gfa_to_vcf_document(
    gfa_path: impl AsRef<Path>,
    ref_file: Option<impl AsRef<Path>>,
) -> Result<VcfDocument> {
    let graph = NativeGfa::load(gfa_path.as_ref())?;
    let reference_names = match ref_file {
        Some(path) => read_reference_names(path.as_ref())?,
        None => Vec::new(),
    };
    graph.to_vcf_document(&reference_names)
}

impl NativeGfa {
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let text = fs::read_to_string(path)?;
        Self::parse(&text)
    }

    pub fn parse(text: &str) -> Result<Self> {
        let mut segments = Vec::new();
        let mut links = Vec::new();
        let mut paths = Vec::new();
        let mut segment_names = HashSet::new();
        let mut path_names = HashSet::new();

        for (line_idx, line) in text.lines().enumerate() {
            let line_no = line_idx + 1;
            if line.trim().is_empty() {
                continue;
            }
            let fields: Vec<&str> = line.split('\t').collect();
            match fields.first().copied() {
                Some("H") => {}
                Some("S") => {
                    if fields.len() < 3 {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: S record requires name and sequence"
                        )));
                    }
                    let name = fields[1];
                    let sequence = fields[2];
                    if name.is_empty() {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: segment name must be nonempty"
                        )));
                    }
                    if sequence == "*" {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: unknown segment sequence '*' is unsupported"
                        )));
                    }
                    if !segment_names.insert(name.to_string()) {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: duplicate segment name '{name}'"
                        )));
                    }
                    segments.push(SegmentRecord {
                        name: name.to_string(),
                        sequence: sequence.to_string(),
                    });
                }
                Some("L") => {
                    if fields.len() < 6 {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: L record requires six core fields"
                        )));
                    }
                    if fields[5] != "0M" {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: only 0M GFA links are supported"
                        )));
                    }
                    links.push(LinkRecord {
                        source: Step::new(fields[1], Strand::from_gfa(fields[2])?),
                        target: Step::new(fields[3], Strand::from_gfa(fields[4])?),
                    });
                }
                Some("P") => {
                    if fields.len() < 4 {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: P record requires name, steps, and overlaps"
                        )));
                    }
                    let name = fields[1];
                    if name.is_empty() {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: path name must be nonempty"
                        )));
                    }
                    if !path_names.insert(name.to_string()) {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: duplicate path name '{name}'"
                        )));
                    }
                    let steps = parse_path_steps(fields[2], line_no)?;
                    if steps.is_empty() {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: path must contain at least one step"
                        )));
                    }
                    paths.push(PathRecord {
                        name: name.to_string(),
                        sample: sample_name(name),
                        steps,
                    });
                }
                Some("W") => {
                    if fields.len() < 7 {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: W record requires sample, haplotype, sequence id, start, end, and walk"
                        )));
                    }
                    let sample = fields[1];
                    if sample.is_empty() || sample == "*" {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: W record sample must be concrete"
                        )));
                    }
                    let start = parse_optional_u64(fields[4], line_no, "W start")?;
                    let end = parse_optional_u64(fields[5], line_no, "W end")?;
                    let name = walk_path_name(sample, fields[2], fields[3], start, end);
                    if !path_names.insert(name.clone()) {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: duplicate path name '{name}'"
                        )));
                    }
                    let steps = parse_walk_steps(fields[6], line_no)?;
                    if steps.is_empty() {
                        return Err(Error::invalid_gfa(format!(
                            "line {line_no}: W walk must contain at least one step"
                        )));
                    }
                    paths.push(PathRecord {
                        name,
                        sample: sample.to_string(),
                        steps,
                    });
                }
                Some("C") | Some("J") => {
                    return Err(Error::invalid_gfa(format!(
                        "line {line_no}: GFA {} records are outside the accepted subset",
                        fields[0]
                    )));
                }
                Some(kind) => {
                    return Err(Error::invalid_gfa(format!(
                        "line {line_no}: unsupported GFA record kind '{kind}'"
                    )));
                }
                None => {}
            }
        }

        let segment_index = segments
            .iter()
            .enumerate()
            .map(|(index, segment)| (segment.name.clone(), index))
            .collect();
        let graph = Self {
            segments,
            links,
            paths,
            segment_index,
            n_gaps_as_missing: false,
        };
        graph.validate()?;
        Ok(graph)
    }

    fn validate(&self) -> Result<()> {
        if self.segments.is_empty() {
            return Err(Error::invalid_gfa("GFA must contain at least one segment"));
        }
        if self.paths.is_empty() {
            return Err(Error::invalid_gfa("GFA must contain at least one path"));
        }

        let segment_names: HashSet<&str> = self.segments.iter().map(|s| s.name.as_str()).collect();
        for link in &self.links {
            if !segment_names.contains(link.source.segment.as_str()) {
                return Err(Error::invalid_gfa(format!(
                    "link source segment '{}' is not declared",
                    link.source.segment
                )));
            }
            if !segment_names.contains(link.target.segment.as_str()) {
                return Err(Error::invalid_gfa(format!(
                    "link target segment '{}' is not declared",
                    link.target.segment
                )));
            }
        }

        let link_set = self.bidirected_link_set();
        for path in &self.paths {
            for step in &path.steps {
                if !segment_names.contains(step.segment.as_str()) {
                    return Err(Error::invalid_gfa(format!(
                        "path '{}' references undeclared segment '{}'",
                        path.name, step.segment
                    )));
                }
            }
            for window in path.steps.windows(2) {
                let edge = (window[0].clone(), window[1].clone());
                if !link_set.contains(&edge) {
                    return Err(Error::invalid_gfa(format!(
                        "path '{}' has no 0M link between {} and {}",
                        path.name,
                        window[0].token(),
                        window[1].token()
                    )));
                }
            }
        }
        Ok(())
    }

    fn bidirected_link_set(&self) -> HashSet<(Step, Step)> {
        let mut links = HashSet::new();
        for link in &self.links {
            links.insert((link.source.clone(), link.target.clone()));
            links.insert((link.target.reverse(), link.source.reverse()));
        }
        links
    }

    pub fn with_n_gaps_as_missing(mut self, enabled: bool) -> Self {
        self.n_gaps_as_missing = enabled;
        self
    }

    pub fn to_vcf_document(&self, reference_names: &[String]) -> Result<VcfDocument> {
        let reference_idx = self.reference_path_index(reference_names)?;
        let reference = &self.paths[reference_idx];
        let sample_paths = self.sample_paths();
        let samples = self.sample_order();

        let calls =
            if let Some(call) = self.try_hairpin_call(reference_idx, &samples, &sample_paths)? {
                vec![call]
            } else {
                self.flubble_calls(reference_idx, &samples, &sample_paths)?
            };

        Ok(VcfDocument::new(samples, calls)
            .with_source("povu-rs-native")
            .with_contigs(vec![Contig::new(
                reference.name.clone(),
                Some(self.path_len(reference)?),
            )]))
    }

    pub fn decompose_flubbles(&self, reference_names: &[String]) -> Result<FlubbleDecomposition> {
        let reference_idx = self.reference_path_index(reference_names)?;
        let reference = &self.paths[reference_idx];
        let candidates = self.candidate_sites(reference_idx)?;
        let leaf_keys = leaf_site_keys(&candidates);
        let leaf_set = leaf_keys.into_iter().collect::<HashSet<_>>();
        let mut sites = Vec::with_capacity(candidates.len());

        for (key, site) in &candidates {
            let start = reference.steps[site.start_idx].clone();
            let end = reference.steps[site.end_idx].clone();
            let id = format!("{}{}", start.token(), end.token());
            let parent_id = nearest_parent_id(&candidates, site, reference);
            let level = nesting_level(&candidates, site);
            sites.push(FlubbleSite {
                id,
                parent_id,
                level,
                reference_start_step: site.start_idx,
                reference_end_step: site.end_idx,
                start,
                end,
                is_leaf: leaf_set.contains(key),
            });
        }

        sites.sort_by_key(|site| (site.reference_start_step, site.reference_end_step));
        Ok(FlubbleDecomposition {
            reference_path: reference.name.clone(),
            reference_path_index: reference_idx,
            sites,
        })
    }

    fn reference_path_index(&self, reference_names: &[String]) -> Result<usize> {
        if reference_names.is_empty() {
            return Ok(0);
        }
        self.paths
            .iter()
            .position(|path| {
                reference_names.iter().any(|name| {
                    path.name == *name || path.sample == *name || path.name.starts_with(name)
                })
            })
            .ok_or_else(|| {
                Error::invalid_gfa(format!(
                    "none of the requested reference names matched a path: {}",
                    reference_names.join(",")
                ))
            })
    }

    fn sample_paths(&self) -> BTreeMap<String, Vec<usize>> {
        let mut by_sample = BTreeMap::<String, Vec<usize>>::new();
        for (idx, path) in self.paths.iter().enumerate() {
            by_sample.entry(path.sample.clone()).or_default().push(idx);
        }
        by_sample
    }

    fn sample_order(&self) -> Vec<String> {
        let mut seen = HashSet::new();
        let mut samples = Vec::new();
        for path in &self.paths {
            if seen.insert(path.sample.as_str()) {
                samples.push(path.sample.clone());
            }
        }
        samples
    }

    fn flubble_calls(
        &self,
        reference_idx: usize,
        samples: &[String],
        sample_paths: &BTreeMap<String, Vec<usize>>,
    ) -> Result<Vec<VariantCall>> {
        let reference = &self.paths[reference_idx];
        let reference_positions = self.reference_positions(reference)?;
        let candidates = laminar_sites(self.candidate_sites(reference_idx)?);
        let mut calls = Vec::new();
        // A bubble the reference passes more than once gets one record per pass: the first keeps the
        // bubble ID, later passes (in path order) get _2, _3, ... so that record IDs stay unique
        let mut passes = HashMap::<String, usize>::new();
        // Each sample allele is read from the path stretch that the collinear matching (the one that
        // found the sites) pairs with this site's reference steps, so every pass of a repeated bubble
        // is genotyped from its own traversal
        let reference_index = reference_step_index(&reference.steps);
        let reference_offsets = self.step_offsets(&reference.steps)?;
        let matched = self
            .paths
            .par_iter()
            .map(|path| {
                let matches = self.placed_matches(&reference_index, &reference_offsets, path)?;
                let mut gaps = Vec::new();
                for window in matches.windows(2) {
                    let ((ref_start, path_start), (ref_end, path_end)) = (window[0], window[1]);
                    if ref_end > ref_start
                        && path_end > path_start
                        && self.is_n_gap(
                            &reference.steps[ref_start + 1..ref_end],
                            &path.steps[path_start + 1..path_end],
                        )?
                    {
                        gaps.push((path_start, path_end));
                    }
                }
                Ok((matches.into_iter().collect::<HashMap<usize, usize>>(), gaps))
            })
            .collect::<Result<Vec<_>>>()?;

        // Every site with an ALT is written, enclosing ones too; levels count written sites only (as vg deconstruct -a)
        let mut written = Vec::new();
        for site in candidates.values() {
            let ref_internal = reference.steps[site.start_idx + 1..site.end_idx].to_vec();
            let mut alt_steps = BTreeMap::<Vec<Step>, (usize, u64)>::new();
            let mut sample_alleles = BTreeMap::<String, Vec<GenotypeAllele>>::new();

            for sample in samples {
                let mut alleles = Vec::new();
                for path_idx in &sample_paths[sample] {
                    let path = &self.paths[*path_idx];
                    let (pair, gaps) = &matched[*path_idx];
                    let allele = match (pair.get(&site.start_idx), pair.get(&site.end_idx)) {
                        (Some(&from), Some(&to))
                            if from < to && !gaps.iter().any(|&(s, e)| from <= s && e <= to) =>
                        {
                            Some(path.steps[from + 1..to].to_vec())
                        }
                        _ => None,
                    };
                    match allele {
                        None => alleles.push(GenotypeAllele::Missing),
                        Some(steps) if steps == ref_internal => alleles.push(GenotypeAllele::Ref),
                        Some(steps) => {
                            let next_index = alt_steps.len() + 1;
                            let entry = alt_steps.entry(steps).or_insert((next_index, 0));
                            entry.1 += 1;
                            alleles.push(GenotypeAllele::Alt(entry.0));
                        }
                    }
                }
                sample_alleles.insert(sample.clone(), alleles);
            }

            if !alt_steps.is_empty() {
                written.push((site, ref_internal, alt_steps, sample_alleles));
            }
        }

        let sites = written.iter().map(|w| w.0).collect::<Vec<_>>();
        let nesting = site_nesting(&sites);
        for ((site, ref_internal, alt_steps, mut sample_alleles), (level, parent)) in
            written.into_iter().zip(nesting)
        {
            let start = &reference.steps[site.start_idx];
            let end = &reference.steps[site.end_idx];
            let boundary_id = format!("{}{}", start.token(), end.token());
            let parent_id = parent.map(|p| parent_boundary_id(sites[p], reference));

            let mut alt_entries: Vec<_> = alt_steps.iter().collect();
            alt_entries.sort_by_key(|(_steps, (index, _count))| *index);
            let mut alternates = Vec::new();
            for (steps, (_index, count)) in &alt_entries {
                alternates.push(self.alternate_for_site(start, &ref_internal, steps, *count)?);
            }
            let variant_type = alternates[0].variant_type();
            let (alternates, variant_type, ref_allele, ref_traversal, pos) = if alternates
                .iter()
                .all(|alt| alt.variant_type() == variant_type)
            {
                let ref_allele = self.ref_allele_for_site(start, &ref_internal, variant_type)?;
                let ref_traversal = ref_traversal_for_site(start, &ref_internal, variant_type);
                let pos = site_position(
                    site.start_idx,
                    &ref_internal,
                    &reference_positions,
                    variant_type,
                );
                (alternates, variant_type, ref_allele, ref_traversal, pos)
            } else {
                // Mixed types (e.g. a SNV and a deletion of the same base): as vg deconstruct does, every
                // allele is prefixed with the last base of the start node, so REF and ALTs share one anchor.
                let start_sequence = self.step_sequence(start)?;
                let anchor = &start_sequence[start_sequence.len() - 1..];
                let ref_allele = format!("{anchor}{}", self.steps_sequence(&ref_internal)?);
                let mut anchored = Vec::new();
                for (steps, (_index, count)) in alt_entries {
                    let alternate = format!("{anchor}{}", self.steps_sequence(steps)?);
                    anchored.push(AlternateAllele::new(
                        AlleleConstruction::substitution(ref_allele.clone(), alternate),
                        traversal_with_anchor(start, steps),
                        *count,
                    ));
                }
                let pos = reference_positions[site.start_idx] + start_sequence.len() as u64 - 1;
                let ref_traversal = traversal_with_anchor(start, &ref_internal);
                (anchored, VariantType::Sub, ref_allele, ref_traversal, pos)
            };
            let genotypes = samples
                .iter()
                .map(|sample| {
                    GenotypeColumn::new(
                        sample.clone(),
                        sample_alleles
                            .remove(sample)
                            .expect("genotype alleles were populated for each sample"),
                    )
                })
                .collect::<Vec<_>>();
            let reference_allele_count = genotypes
                .iter()
                .flat_map(|column| column.alleles.iter())
                .filter(|allele| matches!(allele, GenotypeAllele::Ref))
                .count() as u64;

            let source = match parent_id {
                Some(parent) => VariantSource::nested_flubble(
                    boundary_id.clone(),
                    parent,
                    level,
                    step_order_key(start, site.start_idx),
                    step_order_key(end, site.end_idx),
                ),
                None => VariantSource::flubble(
                    boundary_id.clone(),
                    level,
                    step_order_key(start, site.start_idx),
                    step_order_key(end, site.end_idx),
                ),
            };

            calls.push(VariantCall {
                source,
                chrom: reference.name.clone(),
                contig_order: 0,
                pos,
                id: match passes
                    .entry(boundary_id.clone())
                    .and_modify(|n| *n += 1)
                    .or_insert(1)
                {
                    1 => boundary_id,
                    n => format!("{boundary_id}_{n}"),
                },
                ref_allele,
                ref_traversal,
                alternates,
                variant_type,
                tangled: false,
                reference_allele_count,
                genotypes,
            });
        }

        calls.sort_by_key(VariantCall::order_key);
        Ok(calls)
    }

    /// Sites from the graph: consecutive reference steps whose segments are cycle equivalent.
    fn candidate_sites(&self, reference_idx: usize) -> Result<BTreeMap<SiteKey, SiteDraft>> {
        let reference = &self.paths[reference_idx];
        let segments = reference
            .steps
            .iter()
            .map(|step| self.segment_index[&step.segment])
            .collect::<Vec<_>>();
        let (classes, degree) = self.segment_classes(reference);
        let mut first = HashMap::<usize, usize>::new();
        for (idx, &segment) in segments.iter().enumerate() {
            first.entry(segment).or_insert(idx);
        }
        let mut last = HashMap::<u128, usize>::new();
        let mut candidates = BTreeMap::<SiteKey, SiteDraft>::new();
        for (end_idx, &segment) in segments.iter().enumerate() {
            if classes[segment] == 0 {
                continue;
            }
            if let Some(start_idx) = last.insert(classes[segment], end_idx) {
                // skip pairs that wrap back around a repeat; adjacent steps need another link between them
                if first[&segments[start_idx]] >= first[&segment] {
                    continue;
                }
                let (exit, entry) = (
                    exit_side(segments[start_idx], reference.steps[start_idx].strand),
                    entry_side(segment, reference.steps[end_idx].strand),
                );
                if end_idx > start_idx + 1 || degree[exit] > 1 || degree[entry] > 1 {
                    candidates.insert((start_idx, end_idx), SiteDraft { start_idx, end_idx });
                }
            }
        }
        Ok(candidates)
    }

    /// Per segment, a hash of its bracket set (BRIDGE: none, 0: not reached from the reference); and links per side.
    fn segment_classes(&self, reference: &PathRecord) -> (Vec<u128>, Vec<u32>) {
        let sides = 2 * self.segments.len();
        // edges: one per segment, then the distinct links
        let mut edges = (0..self.segments.len())
            .map(|segment| (2 * segment, 2 * segment + 1))
            .collect::<Vec<_>>();
        let mut seen = HashSet::new();
        for link in &self.links {
            let a = exit_side(self.segment_index[&link.source.segment], link.source.strand);
            let b = entry_side(self.segment_index[&link.target.segment], link.target.strand);
            if a != b && seen.insert((a.min(b), a.max(b))) {
                edges.push((a, b));
            }
        }
        let mut degree = vec![0u32; sides];
        for &(a, b) in &edges[self.segments.len()..] {
            degree[a] += 1;
            degree[b] += 1;
        }
        let first = &reference.steps[0];
        let root = entry_side(self.segment_index[&first.segment], first.strand);

        let mut offsets = vec![0usize; sides + 1];
        for &(a, b) in &edges {
            offsets[a + 1] += 1;
            offsets[b + 1] += 1;
        }
        for v in 0..sides {
            offsets[v + 1] += offsets[v];
        }
        let mut fill = offsets.clone();
        let mut adjacent = vec![0u32; offsets[sides]];
        for (e, &(a, b)) in edges.iter().enumerate() {
            adjacent[fill[a]] = e as u32;
            fill[a] += 1;
            adjacent[fill[b]] = e as u32;
            fill[b] += 1;
        }

        // iterative DFS: 0 unvisited, 1 on the stack, 2 done
        let mut state = vec![0u8; sides];
        let mut parent_edge = vec![u32::MAX; sides];
        let mut subtree = vec![0u128; sides];
        let mut label = vec![0u128; edges.len()];
        let mut stack = vec![(root, offsets[root])];
        state[root] = 1;
        while let Some(&mut (v, ref mut next)) = stack.last_mut() {
            if *next == offsets[v + 1] {
                stack.pop();
                state[v] = 2;
                if parent_edge[v] != u32::MAX {
                    let e = parent_edge[v] as usize;
                    label[e] = subtree[v];
                    let u = edges[e].0 + edges[e].1 - v;
                    subtree[u] ^= subtree[v];
                }
                continue;
            }
            let e = adjacent[*next] as usize;
            *next += 1;
            let w = edges[e].0 + edges[e].1 - v;
            if e as u32 == parent_edge[v] || w == v {
                continue;
            }
            match state[w] {
                0 => {
                    state[w] = 1;
                    parent_edge[w] = e as u32;
                    stack.push((w, offsets[w]));
                }
                // back edge to an ancestor: a bracket of every tree edge between them
                1 => {
                    label[e] = bracket_label(e as u64);
                    subtree[v] ^= label[e];
                    subtree[w] ^= label[e];
                }
                _ => {}
            }
        }
        label.truncate(self.segments.len());
        for (segment, class) in label.iter_mut().enumerate() {
            if *class == 0 && state[2 * segment] != 0 {
                *class = BRIDGE;
            }
        }
        (label, degree)
    }

    fn is_n_gap(&self, reference_internal: &[Step], path_internal: &[Step]) -> Result<bool> {
        if !self.n_gaps_as_missing
            || path_internal.is_empty()
            || path_internal == reference_internal
        {
            return Ok(false);
        }
        for step in path_internal {
            if !self
                .step_sequence(step)?
                .bytes()
                .all(|b| b == b'N' || b == b'n')
            {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Start offset (bp) of each step, plus the total length.
    fn step_offsets(&self, steps: &[Step]) -> Result<Vec<u64>> {
        let mut offsets = Vec::with_capacity(steps.len() + 1);
        let mut next = 0_u64;
        offsets.push(next);
        for step in steps {
            let index = self.segment_index.get(&step.segment).ok_or_else(|| {
                Error::invalid_gfa(format!("unknown segment '{}'", step.segment))
            })?;
            next += self.segments[*index].sequence.len() as u64;
            offsets.push(next);
        }
        Ok(offsets)
    }

    /// Collinear matches of `path` to the reference, filtered by `placed_blocks`.
    fn placed_matches(
        &self,
        reference_index: &HashMap<Step, Vec<usize>>,
        reference_offsets: &[u64],
        path: &PathRecord,
    ) -> Result<Vec<(usize, usize)>> {
        let matches = collinear_matches(reference_index, &path.steps);
        Ok(placed_blocks(
            matches,
            reference_offsets,
            &self.step_offsets(&path.steps)?,
        ))
    }

    fn try_hairpin_call(
        &self,
        reference_idx: usize,
        samples: &[String],
        sample_paths: &BTreeMap<String, Vec<usize>>,
    ) -> Result<Option<VariantCall>> {
        let reference = &self.paths[reference_idx];
        let Some((alt_idx, _)) = self
            .paths
            .iter()
            .enumerate()
            .find(|(idx, path)| *idx != reference_idx && is_reverse_path(reference, path))
        else {
            return Ok(None);
        };

        let positions = self.reference_positions(reference)?;
        let Some(first) = reference.steps.first() else {
            return Ok(None);
        };
        let Some(last) = reference.steps.last() else {
            return Ok(None);
        };
        let boundary_id = format!("{}{}", first.token(), last.token());
        let ref_allele = self.steps_sequence(&reference.steps)?;
        let alt_allele = self.steps_sequence(&self.paths[alt_idx].steps)?;
        let ref_traversal = traversal(&reference.steps);
        let alt_traversal = traversal(&self.paths[alt_idx].steps);

        let genotypes = samples
            .iter()
            .map(|sample| {
                let alleles = sample_paths[sample]
                    .iter()
                    .map(|path_idx| {
                        if *path_idx == reference_idx {
                            GenotypeAllele::Ref
                        } else if *path_idx == alt_idx {
                            GenotypeAllele::Alt(1)
                        } else {
                            GenotypeAllele::Missing
                        }
                    })
                    .collect();
                GenotypeColumn::new(sample.clone(), alleles)
            })
            .collect::<Vec<_>>();
        let reference_allele_count = genotypes
            .iter()
            .flat_map(|column| column.alleles.iter())
            .filter(|allele| matches!(allele, GenotypeAllele::Ref))
            .count() as u64;

        Ok(Some(VariantCall {
            source: VariantSource::hairpin(
                boundary_id.clone(),
                step_order_key(first, 0),
                step_order_key(last, reference.steps.len().saturating_sub(1)),
            ),
            chrom: reference.name.clone(),
            contig_order: 0,
            pos: positions.get(1).copied().unwrap_or(1),
            id: boundary_id,
            ref_allele: ref_allele.clone(),
            ref_traversal,
            alternates: vec![AlternateAllele::new(
                AlleleConstruction::reverse_substitution(ref_allele, alt_allele),
                alt_traversal,
                1,
            )],
            variant_type: VariantType::Subr,
            tangled: false,
            reference_allele_count,
            genotypes,
        }))
    }

    fn alternate_for_site(
        &self,
        start: &Step,
        ref_internal: &[Step],
        alt_internal: &[Step],
        count: u64,
    ) -> Result<AlternateAllele> {
        let anchor = self.anchor_base(start)?;
        let alt_traversal;
        let construction = if ref_internal.is_empty() {
            let inserted = self.steps_sequence(alt_internal)?;
            alt_traversal = traversal_with_anchor(start, alt_internal);
            AlleleConstruction::insertion(anchor, inserted)
        } else if alt_internal.is_empty() {
            let deleted = self.steps_sequence(ref_internal)?;
            alt_traversal = start.token();
            AlleleConstruction::deletion(anchor, deleted)
        } else {
            let reference = self.steps_sequence(ref_internal)?;
            let alternate = self.steps_sequence(alt_internal)?;
            alt_traversal = traversal(alt_internal);
            AlleleConstruction::substitution(reference, alternate)
        };
        Ok(AlternateAllele::new(construction, alt_traversal, count))
    }

    fn ref_allele_for_site(
        &self,
        start: &Step,
        ref_internal: &[Step],
        variant_type: VariantType,
    ) -> Result<String> {
        match variant_type {
            VariantType::Ins => self.anchor_base(start),
            VariantType::Del => Ok(format!(
                "{}{}",
                self.anchor_base(start)?,
                self.steps_sequence(ref_internal)?
            )),
            VariantType::Sub => self.steps_sequence(ref_internal),
            VariantType::Subr => unreachable!("SUBR is handled by hairpin extraction"),
        }
    }

    /// Last base of the start step: the INS/DEL anchor (as vg deconstruct and povu C++).
    fn anchor_base(&self, start: &Step) -> Result<String> {
        let sequence = self.step_sequence(start)?;
        Ok(sequence[sequence.len() - 1..].to_string())
    }

    fn step_sequence(&self, step: &Step) -> Result<String> {
        let segment = self
            .segment_index
            .get(&step.segment)
            .map(|&index| &self.segments[index])
            .ok_or_else(|| Error::invalid_gfa(format!("unknown segment '{}'", step.segment)))?;
        Ok(match step.strand {
            Strand::Forward => segment.sequence.clone(),
            Strand::Reverse => reverse_complement(&segment.sequence),
        })
    }

    fn steps_sequence(&self, steps: &[Step]) -> Result<String> {
        let mut sequence = String::new();
        for step in steps {
            sequence.push_str(&self.step_sequence(step)?);
        }
        Ok(sequence)
    }

    fn path_len(&self, path: &PathRecord) -> Result<u64> {
        Ok(self.steps_sequence(&path.steps)?.len() as u64)
    }

    fn reference_positions(&self, reference: &PathRecord) -> Result<Vec<u64>> {
        let mut positions = Vec::with_capacity(reference.steps.len());
        let mut next = 1_u64;
        for step in &reference.steps {
            positions.push(next);
            next += self.step_sequence(step)?.len() as u64;
        }
        Ok(positions)
    }
}

type SiteKey = (usize, usize);

#[derive(Clone, Debug, PartialEq, Eq)]
struct SiteDraft {
    start_idx: usize,
    end_idx: usize,
}

fn parse_path_steps(value: &str, line_no: usize) -> Result<Vec<Step>> {
    if value.is_empty() {
        return Ok(Vec::new());
    }
    value
        .split(',')
        .map(|token| {
            let Some(strand_char) = token.chars().last() else {
                return Err(Error::invalid_gfa(format!(
                    "line {line_no}: empty path step"
                )));
            };
            let segment = &token[..token.len() - strand_char.len_utf8()];
            if segment.is_empty() {
                return Err(Error::invalid_gfa(format!(
                    "line {line_no}: path step has empty segment name"
                )));
            }
            Ok(Step::new(segment, Strand::from_step_suffix(strand_char)?))
        })
        .collect()
}

fn parse_walk_steps(value: &str, line_no: usize) -> Result<Vec<Step>> {
    if value.is_empty() || value == "*" {
        return Ok(Vec::new());
    }

    let mut steps = Vec::new();
    let mut idx = 0;
    while idx < value.len() {
        let orient = value[idx..]
            .chars()
            .next()
            .expect("idx is in bounds for W walk");
        let strand = match orient {
            '>' => Strand::Forward,
            '<' => Strand::Reverse,
            other => {
                return Err(Error::invalid_gfa(format!(
                    "line {line_no}: W walk segment must start with '>' or '<', found '{other}'"
                )))
            }
        };
        idx += orient.len_utf8();

        let segment_start = idx;
        while idx < value.len() {
            let ch = value[idx..]
                .chars()
                .next()
                .expect("idx is in bounds for W walk segment");
            if ch == '>' || ch == '<' {
                break;
            }
            idx += ch.len_utf8();
        }
        if segment_start == idx {
            return Err(Error::invalid_gfa(format!(
                "line {line_no}: W walk contains an empty segment name"
            )));
        }
        steps.push(Step::new(&value[segment_start..idx], strand));
    }

    Ok(steps)
}

fn parse_optional_u64(value: &str, line_no: usize, label: &str) -> Result<Option<u64>> {
    if value == "*" {
        return Ok(None);
    }
    value.parse::<u64>().map(Some).map_err(|err| {
        Error::invalid_gfa(format!(
            "line {line_no}: invalid {label} coordinate '{value}': {err}"
        ))
    })
}

fn sample_name(path_name: &str) -> String {
    path_name
        .split('#')
        .next()
        .filter(|name| !name.is_empty())
        .unwrap_or(path_name)
        .to_string()
}

fn walk_path_name(
    sample: &str,
    haplotype: &str,
    sequence_id: &str,
    start: Option<u64>,
    end: Option<u64>,
) -> String {
    let base = if haplotype != "*" && sequence_id != "*" {
        format!("{sample}#{haplotype}#{sequence_id}")
    } else if sequence_id != "*" {
        format!("{sample}#{sequence_id}")
    } else {
        sample.to_string()
    };

    match (start, end) {
        (Some(start), Some(end)) => format!("{base}:{start}-{end}"),
        _ => base,
    }
}

fn read_reference_names(path: &Path) -> Result<Vec<String>> {
    let text = fs::read_to_string(path)?;
    Ok(text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(|line| line.split_whitespace().next().unwrap_or(line).to_string())
        .collect())
}

fn reference_step_index(reference: &[Step]) -> HashMap<Step, Vec<usize>> {
    let mut index = HashMap::<Step, Vec<usize>>::new();
    for (idx, step) in reference.iter().enumerate() {
        index.entry(step.clone()).or_default().push(idx);
    }
    index
}

/// Class of the segments in no cycle: bridges on the reference are the top-level chain.
const BRIDGE: u128 = u128::MAX;

fn entry_side(segment: usize, strand: Strand) -> usize {
    2 * segment + (strand == Strand::Reverse) as usize
}

fn exit_side(segment: usize, strand: Strand) -> usize {
    2 * segment + (strand == Strand::Forward) as usize
}

/// Deterministic 128-bit pseudo-random label (splitmix64) of a back edge.
fn bracket_label(edge: u64) -> u128 {
    let mix = |x: u64| {
        let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    };
    ((mix(2 * edge) as u128) << 64) | mix(2 * edge + 1) as u128
}

#[derive(Clone, Copy)]
struct MatchTrace {
    ref_idx: usize,
    path_idx: usize,
    prev: Option<usize>,
}

fn collinear_matches(
    reference_index: &HashMap<Step, Vec<usize>>,
    path: &[Step],
) -> Vec<(usize, usize)> {
    let mut trace = Vec::<MatchTrace>::new();
    let mut tail_ref = Vec::<usize>::new();
    let mut tail_trace = Vec::<usize>::new();

    for (path_idx, step) in path.iter().enumerate() {
        let Some(ref_positions) = reference_index.get(step) else {
            continue;
        };
        for &ref_idx in ref_positions.iter().rev() {
            let len = tail_ref.partition_point(|&tail| tail < ref_idx);
            let prev = if len > 0 {
                Some(tail_trace[len - 1])
            } else {
                None
            };
            let trace_idx = trace.len();
            trace.push(MatchTrace {
                ref_idx,
                path_idx,
                prev,
            });
            if len == tail_ref.len() {
                tail_ref.push(ref_idx);
                tail_trace.push(trace_idx);
            } else if ref_idx < tail_ref[len] {
                tail_ref[len] = ref_idx;
                tail_trace[len] = trace_idx;
            }
        }
    }

    let mut matches = Vec::with_capacity(tail_trace.len());
    let mut cursor = tail_trace.last().copied();
    while let Some(trace_idx) = cursor {
        let item = trace[trace_idx];
        matches.push((item.ref_idx, item.path_idx));
        cursor = item.prev;
    }
    matches.reverse();
    matches
}

/// Skip difference (bp) between consecutive matches that starts a new block.
const BLOCK_SPLIT_BP: u64 = 1_000;
/// Cost of joining two blocks: open + per bp of skip difference.
const BLOCK_JOIN_OPEN_BP: f64 = 100.0;
const BLOCK_JOIN_COST_PER_BP: f64 = 0.05;

/// Keeps the chain of match blocks with the best matched bp minus join costs, dropping far-placed repeat hits.
fn placed_blocks(
    matches: Vec<(usize, usize)>,
    reference_offsets: &[u64],
    path_offsets: &[u64],
) -> Vec<(usize, usize)> {
    let mut cuts = vec![0];
    for i in 1..matches.len() {
        let (prev, next) = (matches[i - 1], matches[i]);
        let reference_skip = reference_offsets[next.0] - reference_offsets[prev.0];
        let path_skip = path_offsets[next.1] - path_offsets[prev.1];
        if reference_skip.abs_diff(path_skip) > BLOCK_SPLIT_BP {
            cuts.push(i);
        }
    }
    cuts.push(matches.len());
    if cuts.len() <= 2 {
        return matches;
    }
    // per block: reference start and end bp, path start and end bp, matched bp
    let blocks = cuts
        .windows(2)
        .map(|w| {
            let (first, last) = (matches[w[0]], matches[w[1] - 1]);
            let matched: u64 = matches[w[0]..w[1]]
                .iter()
                .map(|&(r, _)| reference_offsets[r + 1] - reference_offsets[r])
                .sum();
            (
                reference_offsets[first.0],
                reference_offsets[last.0 + 1],
                path_offsets[first.1],
                path_offsets[last.1 + 1],
                matched as f64,
            )
        })
        .collect::<Vec<_>>();
    let mut best = blocks.iter().map(|b| b.4).collect::<Vec<_>>();
    let mut prev = vec![None; blocks.len()];
    for k in 0..blocks.len() {
        for l in 0..k {
            let skip_difference = (blocks[k].0 - blocks[l].1).abs_diff(blocks[k].2 - blocks[l].3);
            let score = best[l] + blocks[k].4
                - BLOCK_JOIN_OPEN_BP
                - BLOCK_JOIN_COST_PER_BP * skip_difference as f64;
            if score > best[k] {
                best[k] = score;
                prev[k] = Some(l);
            }
        }
    }
    let mut keep = vec![false; blocks.len()];
    let mut cursor = (0..blocks.len()).max_by(|&a, &b| best[a].total_cmp(&best[b]));
    while let Some(k) = cursor {
        keep[k] = true;
        cursor = prev[k];
    }
    (0..blocks.len())
        .filter(|&k| keep[k])
        .flat_map(|k| matches[cuts[k]..cuts[k + 1]].iter().copied())
        .collect()
}

#[cfg(test)]
fn collinear_matches_dp(reference: &[Step], path: &[Step]) -> Vec<(usize, usize)> {
    let rows = reference.len();
    let cols = path.len();
    let mut dp = vec![vec![0_usize; cols + 1]; rows + 1];
    for i in (0..rows).rev() {
        for j in (0..cols).rev() {
            dp[i][j] = if reference[i] == path[j] {
                1 + dp[i + 1][j + 1]
            } else {
                dp[i + 1][j].max(dp[i][j + 1])
            };
        }
    }

    let mut matches = Vec::new();
    let mut i = 0;
    let mut j = 0;
    while i < rows && j < cols {
        if reference[i] == path[j] {
            matches.push((i, j));
            i += 1;
            j += 1;
        } else if dp[i + 1][j] >= dp[i][j + 1] {
            i += 1;
        } else {
            j += 1;
        }
    }
    matches
}

fn leaf_site_keys(candidates: &BTreeMap<SiteKey, SiteDraft>) -> Vec<SiteKey> {
    candidates
        .iter()
        .filter_map(|(key, site)| {
            let contains_child = candidates
                .values()
                .any(|other| site.start_idx < other.start_idx && other.end_idx < site.end_idx);
            (!contains_child).then_some(*key)
        })
        .collect()
}

fn nesting_level(candidates: &BTreeMap<SiteKey, SiteDraft>, site: &SiteDraft) -> usize {
    candidates
        .values()
        .filter(|other| other.start_idx < site.start_idx && site.end_idx < other.end_idx)
        .count()
}

fn nearest_parent_id(
    candidates: &BTreeMap<SiteKey, SiteDraft>,
    site: &SiteDraft,
    reference: &PathRecord,
) -> Option<String> {
    candidates
        .values()
        .filter(|other| other.start_idx < site.start_idx && site.end_idx < other.end_idx)
        .min_by_key(|other| other.end_idx - other.start_idx)
        .map(|parent| parent_boundary_id(parent, reference))
}

/// Replace sites that cross (one starts inside the other and ends after it) by their union, until no two sites cross,
/// so the sites nest like a snarl tree: two haplotypes that leave and rejoin the reference at staggered points get one
/// site spanning both windows, and no haplotype's sequence is written in two overlapping records. One sweep by start,
/// longer first, with a stack of open sites: a site that ends after the innermost open site containing its start is
/// merged with it and with every open site it then crosses, in O(n log n).
fn laminar_sites(candidates: BTreeMap<SiteKey, SiteDraft>) -> BTreeMap<SiteKey, SiteDraft> {
    let mut order = candidates.into_keys().collect::<Vec<_>>();
    order.sort_by_key(|&(start, end)| (start, std::cmp::Reverse(end)));
    let mut done = Vec::<SiteKey>::new();
    let mut open = Vec::<SiteKey>::new();
    for (start, end) in order {
        while let Some(&top) = open.last() {
            if top.1 > start {
                break;
            }
            done.push(top);
            open.pop();
        }
        let mut site = (start, end);
        while let Some(&top) = open.last() {
            if top.1 >= site.1 {
                break;
            }
            open.pop();
            site = (top.0.min(site.0), site.1);
        }
        if open.last() != Some(&site) {
            open.push(site);
        }
    }
    done.extend(open);
    done.into_iter()
        .map(|(start_idx, end_idx)| ((start_idx, end_idx), SiteDraft { start_idx, end_idx }))
        .collect()
}

/// For each site (distinct reference step ranges), the number of other sites that enclose it (a shared boundary
/// included) and the index of the smallest one (by length, then start): its nesting level and parent. One sweep by
/// start, longer first, so every enclosing site is seen before the site: a Fenwick tree over end steps counts those
/// that end at or after it, and a segment tree over end steps keeps the smallest of them, in O(n log n).
fn site_nesting(sites: &[&SiteDraft]) -> Vec<(u32, Option<usize>)> {
    let size = sites
        .iter()
        .map(|s| s.end_idx + 1)
        .max()
        .unwrap_or(0)
        .next_power_of_two();
    let mut order = (0..sites.len()).collect::<Vec<_>>();
    order.sort_by_key(|&i| (sites[i].start_idx, std::cmp::Reverse(sites[i].end_idx)));
    let mut fenwick = vec![0u32; size + 1];
    let mut smallest = vec![(usize::MAX, usize::MAX, usize::MAX); 2 * size];
    let mut out = vec![(0, None); sites.len()];
    for (inserted, i) in order.into_iter().enumerate() {
        let (start, end) = (sites[i].start_idx, sites[i].end_idx);
        let (mut ended_before, mut k) = (0, end);
        while k > 0 {
            ended_before += fenwick[k];
            k &= k - 1;
        }
        let (mut best, mut lo, mut hi) = (smallest[0], end + size, 2 * size);
        while lo < hi {
            if lo & 1 == 1 {
                best = best.min(smallest[lo]);
                lo += 1;
            }
            if hi & 1 == 1 {
                hi -= 1;
                best = best.min(smallest[hi]);
            }
            lo /= 2;
            hi /= 2;
        }
        out[i] = (
            inserted as u32 - ended_before,
            (best.2 != usize::MAX).then_some(best.2),
        );
        let mut k = end + 1;
        while k <= size {
            fenwick[k] += 1;
            k += k & k.wrapping_neg();
        }
        let mut node = end + size;
        smallest[node] = smallest[node].min((end - start, start, i));
        while node > 1 {
            node /= 2;
            smallest[node] = smallest[2 * node].min(smallest[2 * node + 1]);
        }
    }
    out
}

fn parent_boundary_id(site: &SiteDraft, reference: &PathRecord) -> String {
    format!(
        "{}{}",
        reference.steps[site.start_idx].token(),
        reference.steps[site.end_idx].token()
    )
}

fn ref_traversal_for_site(
    start: &Step,
    ref_internal: &[Step],
    variant_type: VariantType,
) -> String {
    match variant_type {
        VariantType::Ins => start.token(),
        VariantType::Del => traversal_with_anchor(start, ref_internal),
        VariantType::Sub => traversal(ref_internal),
        VariantType::Subr => unreachable!("SUBR is handled by hairpin extraction"),
    }
}

fn site_position(
    start_idx: usize,
    ref_internal: &[Step],
    reference_positions: &[u64],
    variant_type: VariantType,
) -> u64 {
    match variant_type {
        VariantType::Ins | VariantType::Del => reference_positions[start_idx + 1] - 1,
        VariantType::Sub => {
            if ref_internal.is_empty() {
                reference_positions[start_idx]
            } else {
                reference_positions[start_idx + 1]
            }
        }
        VariantType::Subr => unreachable!("SUBR is handled by hairpin extraction"),
    }
}

fn traversal(steps: &[Step]) -> String {
    steps.iter().map(Step::token).collect()
}

fn traversal_with_anchor(start: &Step, rest: &[Step]) -> String {
    let mut value = start.token();
    value.push_str(&traversal(rest));
    value
}

fn is_reverse_path(reference: &PathRecord, path: &PathRecord) -> bool {
    reference.steps.len() == path.steps.len()
        && reference
            .steps
            .iter()
            .zip(path.steps.iter().rev())
            .all(|(left, right)| {
                left.segment == right.segment && left.strand == right.strand.flip()
            })
}

fn step_order_key(step: &Step, fallback: usize) -> u64 {
    step.segment.parse::<u64>().unwrap_or(fallback as u64)
}

fn reverse_complement(sequence: &str) -> String {
    sequence
        .chars()
        .rev()
        .map(|base| match base {
            'A' | 'a' => 'T',
            'C' | 'c' => 'G',
            'G' | 'g' => 'C',
            'T' | 't' => 'A',
            'N' | 'n' => 'N',
            other => other,
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fwd(name: &str) -> Step {
        Step::new(name, Strand::Forward)
    }

    #[test]
    fn sparse_collinear_matches_preserve_lcs_length_with_repeats() {
        let reference = vec![
            fwd("A"),
            fwd("B"),
            fwd("A"),
            fwd("C"),
            fwd("D"),
            fwd("A"),
            fwd("E"),
        ];
        let path = vec![fwd("A"), fwd("B"), fwd("C"), fwd("A"), fwd("D"), fwd("E")];

        let sparse = collinear_matches(&reference_step_index(&reference), &path);
        let dp = collinear_matches_dp(&reference, &path);

        assert_eq!(sparse.len(), dp.len());
        for window in sparse.windows(2) {
            assert!(window[0].0 < window[1].0);
            assert!(window[0].1 < window[1].1);
        }
        for (ref_idx, path_idx) in sparse {
            assert_eq!(reference[ref_idx], path[path_idx]);
        }
    }
}
