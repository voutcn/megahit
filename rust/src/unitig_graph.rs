use crate::sdbg::{NULL_ID, Sdbg, TraversalCache};
use crate::seq_to_sdbg::{ParallelActivity, indexed_map};
use rayon::ThreadPool;
use std::cmp::Ordering;
#[cfg(test)]
use std::sync::atomic::AtomicUsize;

const HYBRID_CACHE_EDGE_LIMIT: u64 = 16_000_000;

const DELETED: u8 = 0x1;
const VISITED: u8 = 0x2;

pub fn validate_vertex_count(vertex_count: usize) -> Result<(), String> {
    if vertex_count >= (u32::MAX - 1) as usize {
        return Err(format!(
            "too many unitig vertices ({} >= {})",
            vertex_count,
            (u32::MAX - 1) as usize
        ));
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct VertexAdapter {
    id: usize,
    strand: usize,
}

impl VertexAdapter {
    pub fn id(self) -> usize {
        self.id
    }

    pub fn strand(self) -> usize {
        self.strand
    }

    pub fn reversed(mut self) -> Self {
        self.strand ^= 1;
        self
    }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct AdapterList {
    values: [VertexAdapter; 4],
    len: usize,
}

impl AdapterList {
    fn new() -> Self {
        Self::default()
    }

    fn push(&mut self, adapter: VertexAdapter) -> Result<(), String> {
        if self.len == self.values.len() {
            return Err("SdBG node has more than four neighbors".to_string());
        }
        self.values[self.len] = adapter;
        self.len += 1;
        Ok(())
    }
}

impl std::ops::Deref for AdapterList {
    type Target = [VertexAdapter];

    fn deref(&self) -> &Self::Target {
        &self.values[..self.len]
    }
}

impl std::ops::DerefMut for AdapterList {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.values[..self.len]
    }
}

impl IntoIterator for AdapterList {
    type Item = VertexAdapter;
    type IntoIter = std::iter::Take<std::array::IntoIter<VertexAdapter, 4>>;

    fn into_iter(self) -> Self::IntoIter {
        self.values.into_iter().take(self.len)
    }
}

impl<'a> IntoIterator for &'a AdapterList {
    type Item = &'a VertexAdapter;
    type IntoIter = std::slice::Iter<'a, VertexAdapter>;

    fn into_iter(self) -> Self::IntoIter {
        self.values[..self.len].iter()
    }
}

impl AdapterList {
    pub fn sort_by<F>(&mut self, compare: F)
    where
        F: FnMut(&VertexAdapter, &VertexAdapter) -> Ordering,
    {
        self.values[..self.len].sort_by(compare);
    }
}

#[derive(Clone, Copy, Debug, Default)]
struct StrandInfo {
    begin: u64,
    end: u64,
}

#[derive(Clone, Debug)]
struct Vertex {
    strands: [StrandInfo; 2],
    length: u32,
    total_depth: u64,
    is_looped: bool,
    is_palindrome: bool,
    is_changed: bool,
    flags: u8,
    to_delete: bool,
    to_disconnect: [bool; 2],
    revision: u64,
    k1_sequence: Option<String>,
}

impl Vertex {
    fn new(
        begin: u64,
        end: u64,
        reverse_begin: u64,
        reverse_end: u64,
        total_depth: u64,
        length: u32,
        is_looped: bool,
    ) -> Self {
        Self {
            strands: [
                StrandInfo { begin, end },
                StrandInfo {
                    begin: reverse_begin,
                    end: reverse_end,
                },
            ],
            length,
            total_depth,
            is_looped,
            is_palindrome: begin == reverse_begin,
            is_changed: false,
            flags: 0,
            to_delete: false,
            to_disconnect: [false; 2],
            revision: 0,
            k1_sequence: None,
        }
    }

    fn new_k1(
        begin: u64,
        end: u64,
        reverse_begin: u64,
        reverse_end: u64,
        total_depth: u64,
        length: u32,
        sequence: String,
        is_looped: bool,
    ) -> Self {
        let mut vertex = Self::new(
            begin,
            end,
            reverse_begin,
            reverse_end,
            total_depth,
            length,
            is_looped,
        );
        vertex.k1_sequence = Some(sequence);
        vertex
    }
}

struct DisconnectDiscovery {
    old_strands: [StrandInfo; 2],
    new_strands: [StrandInfo; 2],
    new_length: u32,
    new_depth: u64,
}

enum DisconnectDecision {
    Delete,
    Update(DisconnectDiscovery),
}

struct ConstructorPathDiscovery {
    path: Vec<u64>,
    reverse_start: u64,
    reverse_end: u64,
    reverse_path: Vec<u64>,
}

struct ConstructorLoopDiscovery {
    path: Vec<u64>,
    reverse: u64,
    start: u64,
    reverse_start: u64,
}

pub struct UnitigGraph {
    sdbg: Sdbg,
    vertices: Vec<Vertex>,
    id_map: Vec<usize>,
    traversal: TraversalCache,
    traversal_valid: bool,
    traversal_dirty: Vec<bool>,
    #[cfg(test)]
    traversal_builds: usize,
    #[cfg(test)]
    live_lookups: AtomicUsize,
    n_threads: usize,
}

impl UnitigGraph {
    pub fn new(sdbg: Sdbg) -> Result<Self, String> {
        let threads = std::thread::available_parallelism()
            .map_err(|error| error.to_string())?
            .get();
        Self::new_with_threads(sdbg, threads)
    }

    pub fn new_with_threads(sdbg: Sdbg, n_threads: usize) -> Result<Self, String> {
        let pool = if n_threads == 1 {
            None
        } else {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(n_threads)
                    .build()
                    .map_err(|error| error.to_string())?,
            )
        };
        let activity = ParallelActivity::default();
        Self::new_with_pool(sdbg, n_threads, pool.as_ref(), &activity)
    }

    fn new_serial_with_threads(mut sdbg: Sdbg, n_threads: usize) -> Result<Self, String> {
        let traversal = sdbg.build_traversal_cache(n_threads)?;
        let mut locks = vec![false; sdbg.size() as usize];
        let mut vertices = Vec::new();

        for edge in 0..sdbg.size() {
            if locks[edge as usize] || !sdbg.is_valid_edge(edge) || traversal.next(edge).is_some() {
                continue;
            }
            locks[edge as usize] = true;
            let mut will_be_added = true;
            let mut current = edge;
            let mut depth = u64::from(sdbg.edge_multiplicity(edge));
            let mut length = 1_u32;
            while let Some(previous) = traversal.previous(current) {
                current = previous;
                if locks[current as usize] {
                    will_be_added = false;
                    break;
                }
                locks[current as usize] = true;
                depth += u64::from(sdbg.edge_multiplicity(current));
                length += 1;
            }
            if !will_be_added {
                continue;
            }

            let reverse_start = sdbg
                .reverse_complement(edge)
                .ok_or_else(|| format!("missing reverse complement for edge {edge}"))?;
            let reverse_end;
            if locks[reverse_start as usize] {
                reverse_end = sdbg
                    .reverse_complement(current)
                    .ok_or_else(|| format!("missing reverse complement for edge {current}"))?;
                if edge.max(current) < reverse_start.max(reverse_end) {
                    will_be_added = false;
                }
            } else {
                locks[reverse_start as usize] = true;
                let mut reverse_current = reverse_start;
                let mut full_extension = true;
                let mut final_reverse_end = reverse_start;
                while let Some(next) = traversal.next(reverse_current) {
                    reverse_current = next;
                    final_reverse_end = reverse_current;
                    if locks[reverse_current as usize] {
                        full_extension = false;
                        break;
                    }
                    locks[reverse_current as usize] = true;
                }
                reverse_end = if full_extension {
                    final_reverse_end
                } else {
                    sdbg.reverse_complement(current)
                        .ok_or_else(|| format!("missing reverse complement for edge {current}"))?
                };
            }
            if will_be_added {
                vertices.push(Vertex::new(
                    current,
                    edge,
                    reverse_start,
                    reverse_end,
                    depth,
                    length,
                    false,
                ));
            }
        }

        for edge in 0..sdbg.size() {
            if locks[edge as usize] || !sdbg.is_valid_edge(edge) {
                continue;
            }
            let mut current = edge;
            let reverse = sdbg
                .reverse_complement(edge)
                .ok_or_else(|| format!("missing reverse complement for edge {edge}"))?;
            let reverse_marked = locks[reverse as usize];
            let mut depth = 0_u64;
            let mut length = 0_u32;
            while !locks[current as usize] {
                locks[current as usize] = true;
                depth += u64::from(sdbg.edge_multiplicity(current));
                length += 1;
                current = traversal
                    .previous(current)
                    .ok_or_else(|| format!("unterminated simple-path loop at edge {current}"))?;
            }
            if current != edge {
                return Err(format!("invalid simple-path loop at edge {edge}"));
            }
            if !reverse_marked {
                let start = traversal
                    .next(edge)
                    .ok_or_else(|| format!("missing loop successor for edge {edge}"))?;
                let reverse_end = sdbg
                    .reverse_complement(edge)
                    .ok_or_else(|| format!("missing reverse complement for edge {edge}"))?;
                let reverse_start = sdbg
                    .reverse_complement(start)
                    .ok_or_else(|| format!("missing reverse complement for edge {start}"))?;
                vertices.push(Vertex::new(
                    start,
                    edge,
                    reverse_end,
                    reverse_start,
                    depth,
                    length,
                    true,
                ));
            }
        }

        validate_vertex_count(vertices.len())?;
        sdbg.free_multiplicity();
        let id_map = vec![NULL_ID; sdbg.size() as usize];
        let traversal_dirty = vec![false; sdbg.size() as usize];
        let mut graph = Self {
            sdbg,
            vertices,
            id_map,
            traversal,
            traversal_valid: true,
            traversal_dirty,
            #[cfg(test)]
            traversal_builds: 1,
            #[cfg(test)]
            live_lookups: AtomicUsize::new(0),
            n_threads,
        };
        for index in 0..graph.vertices.len() {
            let adapter = graph.make_vertex_adapter(index, 0);
            let begin = graph.b(adapter) as usize;
            let reverse_begin = graph.rb(adapter) as usize;
            graph.id_map[begin] = index;
            graph.id_map[reverse_begin] = index;
        }
        Ok(graph)
    }

    fn new_with_pool(
        mut sdbg: Sdbg,
        n_threads: usize,
        pool: Option<&ThreadPool>,
        activity: &ParallelActivity,
    ) -> Result<Self, String> {
        if sdbg.k() == 1 {
            return Self::new_k1(sdbg, n_threads, pool);
        }
        let Some(pool) = pool else {
            return Self::new_serial_with_threads(sdbg, n_threads);
        };
        let traversal = sdbg.build_traversal_cache_with_pool(pool)?;
        let mut locks = vec![false; sdbg.size() as usize];
        let mut vertices = Vec::new();
        let candidates = (0..sdbg.size())
            .filter(|&edge| sdbg.is_valid_edge(edge) && traversal.next(edge).is_none())
            .collect::<Vec<_>>();
        let discoveries = indexed_map(Some(pool), activity, candidates.len(), |candidate| {
            Ok(Self::discover_constructor_path(
                &sdbg,
                &traversal,
                candidates[candidate],
            ))
        })?;
        for (edge, discovery) in candidates.into_iter().zip(discoveries) {
            if locks[edge as usize] {
                continue;
            }
            let discovery = discovery?;
            locks[edge as usize] = true;
            let mut will_be_added = true;
            let mut current = edge;
            let mut depth = u64::from(sdbg.edge_multiplicity(edge));
            let mut length = 1_u32;
            for &previous in discovery.path.iter().skip(1) {
                current = previous;
                if locks[current as usize] {
                    will_be_added = false;
                    break;
                }
                locks[current as usize] = true;
                depth += u64::from(sdbg.edge_multiplicity(current));
                length += 1;
            }
            if !will_be_added {
                continue;
            }

            let reverse_start = discovery.reverse_start;
            let reverse_end;
            if locks[reverse_start as usize] {
                reverse_end = discovery.reverse_end;
                if edge.max(current) < reverse_start.max(reverse_end) {
                    will_be_added = false;
                }
            } else {
                locks[reverse_start as usize] = true;
                let mut full_extension = true;
                let mut final_reverse_end = reverse_start;
                for &next in discovery.reverse_path.iter().skip(1) {
                    final_reverse_end = next;
                    if locks[next as usize] {
                        full_extension = false;
                        break;
                    }
                    locks[next as usize] = true;
                }
                reverse_end = if full_extension {
                    final_reverse_end
                } else {
                    discovery.reverse_end
                };
            }
            if will_be_added {
                vertices.push(Vertex::new(
                    current,
                    edge,
                    reverse_start,
                    reverse_end,
                    depth,
                    length,
                    false,
                ));
            }
        }

        let candidates = (0..sdbg.size())
            .filter(|&edge| {
                if locks[edge as usize] || !sdbg.is_valid_edge(edge) {
                    return false;
                }
                traversal
                    .previous(edge)
                    .map_or(true, |previous| previous >= edge)
                    && traversal.next(edge).map_or(true, |next| next >= edge)
            })
            .collect::<Vec<_>>();
        let discoveries = indexed_map(Some(pool), activity, candidates.len(), |candidate| {
            Ok(Self::discover_constructor_loop(
                &sdbg,
                &traversal,
                candidates[candidate],
            ))
        })?;
        for (edge, discovery) in candidates.into_iter().zip(discoveries) {
            if locks[edge as usize] || !sdbg.is_valid_edge(edge) {
                continue;
            }
            let discovery = discovery?;
            let reverse_marked = locks[discovery.reverse as usize];
            let mut current = edge;
            let mut depth = 0_u64;
            let mut length = 0_u32;
            for &previous in discovery.path.iter().skip(1) {
                if locks[current as usize] {
                    break;
                }
                locks[current as usize] = true;
                depth += u64::from(sdbg.edge_multiplicity(current));
                length += 1;
                current = previous;
            }
            if current != edge {
                return Err(format!("invalid simple-path loop at edge {edge}"));
            }
            if !reverse_marked {
                vertices.push(Vertex::new(
                    discovery.start,
                    edge,
                    discovery.reverse,
                    discovery.reverse_start,
                    depth,
                    length,
                    true,
                ));
            }
        }

        validate_vertex_count(vertices.len())?;
        sdbg.free_multiplicity();
        let id_map = vec![NULL_ID; sdbg.size() as usize];
        let traversal_dirty = vec![false; sdbg.size() as usize];
        let mut graph = Self {
            sdbg,
            vertices,
            id_map,
            traversal,
            traversal_valid: true,
            traversal_dirty,
            #[cfg(test)]
            traversal_builds: 1,
            #[cfg(test)]
            live_lookups: AtomicUsize::new(0),
            n_threads,
        };
        for index in 0..graph.vertices.len() {
            let adapter = graph.make_vertex_adapter(index, 0);
            let begin = graph.b(adapter) as usize;
            let reverse_begin = graph.rb(adapter) as usize;
            graph.id_map[begin] = index;
            graph.id_map[reverse_begin] = index;
        }
        Ok(graph)
    }

    fn new_k1(mut sdbg: Sdbg, n_threads: usize, pool: Option<&ThreadPool>) -> Result<Self, String> {
        let traversal = match pool {
            Some(pool) => sdbg.build_traversal_cache_with_pool(pool)?,
            None => sdbg.build_traversal_cache(n_threads)?,
        };
        let mut consumed = vec![false; sdbg.size() as usize];
        let mut vertices = Vec::new();
        while let Some(fallback) =
            (0..sdbg.size()).find(|&edge| sdbg.is_valid_edge(edge) && !consumed[edge as usize])
        {
            let start = (0..sdbg.size())
                .find(|&edge| {
                    if !sdbg.is_valid_edge(edge) || consumed[edge as usize] {
                        return false;
                    }
                    !sdbg.incoming_edges(edge).1.into_iter().any(|previous| {
                        sdbg.is_valid_edge(previous) && !consumed[previous as usize]
                    })
                })
                .unwrap_or(fallback);
            let mut path = vec![start];
            let mut orientation_filtered = false;
            let mut closed_cycle = false;
            let mut previous_candidates = Vec::new();
            loop {
                previous_candidates.clear();
                let current = *path.first().unwrap();
                for previous in sdbg.incoming_edges(current).1 {
                    if !sdbg.is_valid_edge(previous) {
                        continue;
                    }
                    if path.contains(&previous) {
                        closed_cycle |= previous == path[0];
                        continue;
                    }
                    let reverse = sdbg.reverse_complement(previous).ok_or_else(|| {
                        format!("missing k=1 reverse complement for edge {previous}")
                    })?;
                    if path.contains(&reverse) {
                        orientation_filtered = true;
                        continue;
                    }
                    previous_candidates.push(previous);
                }
                if previous_candidates.len() != 1 || consumed[previous_candidates[0] as usize] {
                    break;
                }
                let previous = previous_candidates[0];
                if sdbg.unique_prev_edge(current) != Some(previous)
                    || sdbg.unique_next_edge(previous) != Some(current)
                {
                    break;
                }
                path.insert(0, previous);
            }
            let mut candidates = Vec::new();
            loop {
                candidates.clear();
                let current = *path.last().unwrap();
                for next in sdbg.outgoing_edges(current).1 {
                    if !sdbg.is_valid_edge(next) {
                        continue;
                    }
                    if path.contains(&next) {
                        closed_cycle |= next == path[0];
                        continue;
                    }
                    let reverse = sdbg
                        .reverse_complement(next)
                        .ok_or_else(|| format!("missing k=1 reverse complement for edge {next}"))?;
                    if path.contains(&reverse) {
                        orientation_filtered = true;
                        continue;
                    }
                    candidates.push(next);
                }
                if candidates.len() != 1 || consumed[candidates[0] as usize] {
                    break;
                }
                let next = candidates[0];
                if sdbg.unique_next_edge(current) != Some(next)
                    || sdbg.unique_prev_edge(next) != Some(current)
                {
                    break;
                }
                path.push(next);
            }
            let is_looped = closed_cycle && !orientation_filtered && candidates.is_empty();

            let reverse_begin = sdbg
                .reverse_complement(*path.last().unwrap())
                .ok_or_else(|| "missing k=1 reverse path start".to_string())?;
            let reverse_end = sdbg
                .reverse_complement(path[0])
                .ok_or_else(|| "missing k=1 reverse path end".to_string())?;
            let mut sequence = Vec::with_capacity(path.len() + 1);
            sequence.push(base_ascii(sdbg.get_label(path[0])[0])?);
            let mut depth = 0_u64;
            for &edge in &path {
                depth += u64::from(sdbg.edge_multiplicity(edge));
                sequence.push(base_ascii(sdbg.get_w(edge))?);
            }
            let sequence = String::from_utf8(sequence).map_err(|error| error.to_string())?;
            vertices.push(Vertex::new_k1(
                path[0],
                *path.last().unwrap(),
                reverse_begin,
                reverse_end,
                depth,
                path.len() as u32,
                sequence,
                is_looped,
            ));
            for edge in path {
                consumed[edge as usize] = true;
                if let Some(reverse) = sdbg.reverse_complement(edge) {
                    consumed[reverse as usize] = true;
                }
            }
        }

        validate_vertex_count(vertices.len())?;
        sdbg.free_multiplicity();
        let id_map = vec![NULL_ID; sdbg.size() as usize];
        let traversal_dirty = vec![false; sdbg.size() as usize];
        let mut graph = Self {
            sdbg,
            vertices,
            id_map,
            traversal,
            traversal_valid: true,
            traversal_dirty,
            #[cfg(test)]
            traversal_builds: 1,
            #[cfg(test)]
            live_lookups: AtomicUsize::new(0),
            n_threads,
        };
        for index in 0..graph.vertices.len() {
            let adapter = graph.make_vertex_adapter(index, 0);
            let begin = graph.b(adapter) as usize;
            let reverse_begin = graph.rb(adapter) as usize;
            graph.id_map[begin] = index;
            graph.id_map[reverse_begin] = index;
        }
        Ok(graph)
    }

    fn discover_constructor_path(
        sdbg: &Sdbg,
        traversal: &TraversalCache,
        edge: u64,
    ) -> Result<ConstructorPathDiscovery, String> {
        let mut path = vec![edge];
        let mut current = edge;
        while let Some(previous) = traversal.previous(current) {
            path.push(previous);
            current = previous;
        }
        let reverse_start = sdbg
            .reverse_complement(edge)
            .ok_or_else(|| format!("missing reverse complement for edge {edge}"))?;
        let reverse_end = sdbg
            .reverse_complement(current)
            .ok_or_else(|| format!("missing reverse complement for edge {current}"))?;
        let mut reverse_path = vec![reverse_start];
        let mut reverse_current = reverse_start;
        while let Some(next) = traversal.next(reverse_current) {
            reverse_path.push(next);
            reverse_current = next;
        }
        Ok(ConstructorPathDiscovery {
            path,
            reverse_start,
            reverse_end,
            reverse_path,
        })
    }

    fn discover_constructor_loop(
        sdbg: &Sdbg,
        traversal: &TraversalCache,
        edge: u64,
    ) -> Result<ConstructorLoopDiscovery, String> {
        let reverse = sdbg
            .reverse_complement(edge)
            .ok_or_else(|| format!("missing reverse complement for edge {edge}"))?;
        let start = traversal
            .next(edge)
            .ok_or_else(|| format!("missing loop successor for edge {edge}"))?;
        let reverse_start = sdbg
            .reverse_complement(start)
            .ok_or_else(|| format!("missing reverse complement for edge {start}"))?;
        let mut path = vec![edge];
        let mut current = edge;
        loop {
            let previous = traversal
                .previous(current)
                .ok_or_else(|| format!("unterminated simple-path loop at edge {current}"))?;
            let repeated = path.contains(&previous);
            path.push(previous);
            if repeated {
                break;
            }
            current = previous;
        }
        Ok(ConstructorLoopDiscovery {
            path,
            reverse,
            start,
            reverse_start,
        })
    }

    pub fn size(&self) -> usize {
        self.vertices.len()
    }

    pub fn k(&self) -> u32 {
        self.sdbg.k()
    }

    pub fn make_vertex_adapter(&self, id: usize, strand: usize) -> VertexAdapter {
        assert!(id < self.vertices.len());
        assert!(strand < 2);
        VertexAdapter { id, strand }
    }

    pub fn length(&self, adapter: VertexAdapter) -> u32 {
        self.vertices[adapter.id].length
    }

    pub fn total_depth(&self, adapter: VertexAdapter) -> u64 {
        self.vertices[adapter.id].total_depth
    }

    pub fn average_depth(&self, adapter: VertexAdapter) -> f64 {
        self.total_depth(adapter) as f64 / f64::from(self.length(adapter))
    }

    pub fn is_loop(&self, adapter: VertexAdapter) -> bool {
        self.vertices[adapter.id].is_looped
    }

    pub fn is_palindrome(&self, adapter: VertexAdapter) -> bool {
        self.vertices[adapter.id].is_palindrome
    }

    pub fn is_changed(&self, adapter: VertexAdapter) -> bool {
        self.vertices[adapter.id].is_changed
    }

    pub fn is_standalone(&self, adapter: VertexAdapter) -> bool {
        self.is_loop(adapter)
    }

    pub fn b(&self, adapter: VertexAdapter) -> u64 {
        self.vertices[adapter.id].strands[adapter.strand].begin
    }

    pub fn e(&self, adapter: VertexAdapter) -> u64 {
        self.vertices[adapter.id].strands[adapter.strand].end
    }

    pub fn rb(&self, adapter: VertexAdapter) -> u64 {
        self.vertices[adapter.id].strands[adapter.strand ^ 1].begin
    }

    pub fn re(&self, adapter: VertexAdapter) -> u64 {
        self.vertices[adapter.id].strands[adapter.strand ^ 1].end
    }

    pub fn canonical_id(&self, adapter: VertexAdapter) -> u64 {
        self.b(adapter).min(self.rb(adapter))
    }

    fn unique_format(&self, mut adapter: VertexAdapter) -> VertexAdapter {
        if self.canonical_id(adapter) != self.b(adapter) {
            adapter = adapter.reversed();
        }
        adapter
    }

    fn adapter_for_sdbg_edge(&self, edge: u64) -> Result<VertexAdapter, String> {
        let id = self.id_map.get(edge as usize).copied().unwrap_or(NULL_ID);
        if id == NULL_ID {
            return Err(format!("SdBG edge {edge} has no unitig vertex"));
        }
        let mut adapter = self.make_vertex_adapter(id, 0);
        if self.b(adapter) != edge {
            adapter = adapter.reversed();
        }
        Ok(adapter)
    }

    pub fn next_adapters(&self, adapter: VertexAdapter) -> Result<AdapterList, String> {
        let mut adapters = AdapterList::new();
        for edge in self.sdbg.outgoing_edges(self.e(adapter)).1 {
            adapters.push(self.adapter_for_sdbg_edge(edge)?)?;
        }
        Ok(adapters)
    }

    pub fn previous_adapters(&self, adapter: VertexAdapter) -> Result<AdapterList, String> {
        let mut adapters = self.next_adapters(adapter.reversed())?;
        for adapter in adapters.iter_mut() {
            *adapter = adapter.reversed();
        }
        Ok(adapters)
    }

    pub fn out_degree(&self, adapter: VertexAdapter) -> usize {
        self.sdbg.outgoing_edges(self.e(adapter)).1.len()
    }

    pub fn in_degree(&self, adapter: VertexAdapter) -> usize {
        self.out_degree(adapter.reversed())
    }

    fn next_hybrid_edge(&self, edge: u64) -> Option<u64> {
        if self.traversal_valid {
            return self.traversal.next(edge);
        }
        if !self.sdbg.is_valid_edge(edge) || self.traversal_dirty[edge as usize] {
            #[cfg(test)]
            self.live_lookups
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            return self.sdbg.next_simple_path_edge(edge);
        }
        let cached = self.traversal.next(edge);
        if cached.is_some_and(|next| !self.sdbg.is_valid_edge(next)) {
            #[cfg(test)]
            self.live_lookups
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            self.sdbg.next_simple_path_edge(edge)
        } else {
            cached
        }
    }

    fn previous_hybrid_edge(&self, edge: u64) -> Option<u64> {
        if self.traversal_valid {
            return self.traversal.previous(edge);
        }
        if !self.sdbg.is_valid_edge(edge) || self.traversal_dirty[edge as usize] {
            #[cfg(test)]
            self.live_lookups
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            return self.sdbg.prev_simple_path_edge(edge);
        }
        let cached = self.traversal.previous(edge);
        if cached.is_some_and(|previous| !self.sdbg.is_valid_edge(previous)) {
            #[cfg(test)]
            self.live_lookups
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            self.sdbg.prev_simple_path_edge(edge)
        } else {
            cached
        }
    }

    fn next_simple_path_adapter(
        &self,
        adapter: VertexAdapter,
    ) -> Result<Option<VertexAdapter>, String> {
        self.next_hybrid_edge(self.e(adapter))
            .map(|edge| self.adapter_for_sdbg_edge(edge))
            .transpose()
    }

    fn previous_simple_path_adapter(
        &self,
        adapter: VertexAdapter,
    ) -> Result<Option<VertexAdapter>, String> {
        Ok(self
            .next_simple_path_adapter(adapter.reversed())?
            .map(VertexAdapter::reversed))
    }

    fn invalidate_edge(&mut self, edge: u64) {
        if Self::use_hybrid_cache(self.sdbg.size(), self.sdbg.k()) {
            self.traversal_dirty[edge as usize] = true;
            for affected in self.sdbg.outgoing_edges(edge).1 {
                self.traversal_dirty[affected as usize] = true;
                for sibling in self.sdbg.incoming_edges(affected).1 {
                    self.traversal_dirty[sibling as usize] = true;
                }
            }
            for affected in self.sdbg.incoming_edges(edge).1 {
                self.traversal_dirty[affected as usize] = true;
                for sibling in self.sdbg.outgoing_edges(affected).1 {
                    self.traversal_dirty[sibling as usize] = true;
                }
            }
        }
        self.sdbg.set_invalid_edge(edge);
        self.traversal_valid = false;
    }

    pub(crate) fn set_to_delete(&mut self, adapter: VertexAdapter) -> bool {
        let vertex = &mut self.vertices[adapter.id];
        if vertex.to_delete {
            false
        } else {
            vertex.to_delete = true;
            true
        }
    }

    pub(crate) fn set_to_disconnect(&mut self, adapter: VertexAdapter) -> bool {
        let vertex = &mut self.vertices[adapter.id];
        if vertex.to_disconnect[adapter.strand] {
            false
        } else {
            vertex.to_disconnect[adapter.strand] = true;
            true
        }
    }

    fn refresh_disconnected_serial(&mut self) -> Result<(), String> {
        for index in 0..self.vertices.len() {
            let adapter = self.make_vertex_adapter(index, 0);
            if self.vertices[index].to_delete
                || self.is_palindrome(adapter)
                || self.is_loop(adapter)
            {
                continue;
            }
            let disconnect = self.vertices[index].to_disconnect;
            let disconnected = usize::from(disconnect[0]) + usize::from(disconnect[1]);
            if disconnected == 0 {
                continue;
            }
            if self.length(adapter) as usize <= disconnected {
                self.vertices[index].to_delete = true;
                continue;
            }

            let old_start = self.b(adapter);
            let old_end = self.e(adapter);
            let old_reverse_start = self.rb(adapter);
            let old_reverse_end = self.re(adapter);
            let mut new_start = old_start;
            let mut new_end = old_end;
            let mut new_reverse_start = old_reverse_start;
            let mut new_reverse_end = old_reverse_end;
            if disconnect[0] {
                new_start = self
                    .sdbg
                    .next_simple_path_edge(old_start)
                    .ok_or_else(|| format!("cannot disconnect start of unitig {index}"))?;
                new_reverse_end = self
                    .sdbg
                    .prev_simple_path_edge(old_reverse_end)
                    .ok_or_else(|| format!("cannot disconnect reverse end of unitig {index}"))?;
                self.invalidate_edge(old_start);
                self.invalidate_edge(old_reverse_end);
            }
            if disconnect[1] {
                new_reverse_start = self
                    .sdbg
                    .next_simple_path_edge(old_reverse_start)
                    .ok_or_else(|| format!("cannot disconnect reverse start of unitig {index}"))?;
                new_end = self
                    .sdbg
                    .prev_simple_path_edge(old_end)
                    .ok_or_else(|| format!("cannot disconnect end of unitig {index}"))?;
                self.invalidate_edge(old_reverse_start);
                self.invalidate_edge(old_end);
            }
            let new_length = self.length(adapter) - disconnected as u32;
            let new_depth = (self.average_depth(adapter) * f64::from(new_length)).round() as u64;
            self.vertices[index].strands = [
                StrandInfo {
                    begin: new_start,
                    end: new_end,
                },
                StrandInfo {
                    begin: new_reverse_start,
                    end: new_reverse_end,
                },
            ];
            self.vertices[index].length = new_length;
            self.vertices[index].total_depth = new_depth;
            self.vertices[index].revision += 1;
            self.vertices[index].is_palindrome = new_start == new_reverse_start;
            if disconnect[0] {
                self.id_map[old_start as usize] = NULL_ID;
                self.id_map[new_start as usize] = index;
            }
            if disconnect[1] {
                self.id_map[old_reverse_start as usize] = NULL_ID;
                self.id_map[new_reverse_start as usize] = index;
            }
        }
        Ok(())
    }

    pub fn refresh_disconnected(&mut self) -> Result<(), String> {
        let pool = self.build_refresh_pool()?;
        let activity = ParallelActivity::default();
        self.refresh_disconnected_with_pool(pool.as_ref(), &activity)
    }

    fn refresh_disconnected_with_pool(
        &mut self,
        pool: Option<&ThreadPool>,
        activity: &ParallelActivity,
    ) -> Result<(), String> {
        if pool.is_none() {
            return self.refresh_disconnected_serial();
        }
        let candidates = (0..self.vertices.len())
            .filter(|&index| {
                let adapter = self.make_vertex_adapter(index, 0);
                let disconnect = self.vertices[index].to_disconnect;
                !self.vertices[index].to_delete
                    && !self.is_palindrome(adapter)
                    && !self.is_loop(adapter)
                    && (disconnect[0] || disconnect[1])
            })
            .collect::<Vec<_>>();
        let discoveries = indexed_map(pool, activity, candidates.len(), |candidate| {
            self.discover_disconnection(candidates[candidate])
        })?;
        for (index, discovery) in candidates.into_iter().zip(discoveries) {
            match discovery {
                DisconnectDecision::Delete => self.vertices[index].to_delete = true,
                DisconnectDecision::Update(discovery) => {
                    let disconnect = self.vertices[index].to_disconnect;
                    if disconnect[0] {
                        self.invalidate_edge(discovery.old_strands[0].begin);
                        self.invalidate_edge(discovery.old_strands[1].end);
                    }
                    if disconnect[1] {
                        self.invalidate_edge(discovery.old_strands[1].begin);
                        self.invalidate_edge(discovery.old_strands[0].end);
                    }
                    self.vertices[index].strands = discovery.new_strands;
                    self.vertices[index].length = discovery.new_length;
                    self.vertices[index].total_depth = discovery.new_depth;
                    self.vertices[index].revision += 1;
                    self.vertices[index].is_palindrome =
                        discovery.new_strands[0].begin == discovery.new_strands[1].begin;
                    if disconnect[0] {
                        self.id_map[discovery.old_strands[0].begin as usize] = NULL_ID;
                        self.id_map[discovery.new_strands[0].begin as usize] = index;
                    }
                    if disconnect[1] {
                        self.id_map[discovery.old_strands[1].begin as usize] = NULL_ID;
                        self.id_map[discovery.new_strands[1].begin as usize] = index;
                    }
                }
            }
        }
        Ok(())
    }

    fn discover_disconnection(&self, index: usize) -> Result<DisconnectDecision, String> {
        let adapter = self.make_vertex_adapter(index, 0);
        let disconnect = self.vertices[index].to_disconnect;
        let disconnected = usize::from(disconnect[0]) + usize::from(disconnect[1]);
        if self.length(adapter) as usize <= disconnected {
            return Ok(DisconnectDecision::Delete);
        }
        let old_strands = self.vertices[index].strands;
        let mut new_strands = old_strands;
        if disconnect[0] {
            new_strands[0].begin = self
                .sdbg
                .next_simple_path_edge(old_strands[0].begin)
                .ok_or_else(|| format!("cannot disconnect start of unitig {index}"))?;
            new_strands[1].end = self
                .sdbg
                .prev_simple_path_edge(old_strands[1].end)
                .ok_or_else(|| format!("cannot disconnect reverse end of unitig {index}"))?;
        }
        if disconnect[1] {
            new_strands[1].begin = self
                .sdbg
                .next_simple_path_edge(old_strands[1].begin)
                .ok_or_else(|| format!("cannot disconnect reverse start of unitig {index}"))?;
            new_strands[0].end = self
                .sdbg
                .prev_simple_path_edge(old_strands[0].end)
                .ok_or_else(|| format!("cannot disconnect end of unitig {index}"))?;
        }
        let new_length = self.length(adapter) - disconnected as u32;
        let new_depth = (self.average_depth(adapter) * f64::from(new_length)).round() as u64;
        Ok(DisconnectDecision::Update(DisconnectDiscovery {
            old_strands,
            new_strands,
            new_length,
            new_depth,
        }))
    }

    fn refresh_linear_serial(&mut self, set_changed: bool) -> Result<(), String> {
        let mut locks = vec![false; self.vertices.len()];
        for index in 0..self.vertices.len() {
            let initial = self.make_vertex_adapter(index, 0);
            if self.is_standalone(initial) || self.vertices[index].flags & DELETED != 0 {
                continue;
            }
            for strand in 0..2 {
                let adapter = self.make_vertex_adapter(index, strand);
                if self.previous_simple_path_adapter(adapter)?.is_some() {
                    continue;
                }
                if locks[index] {
                    break;
                }
                locks[index] = true;
                let mut linear_path = Vec::new();
                let mut next = self.next_simple_path_adapter(adapter)?;
                while let Some(current) = next {
                    linear_path.push(current);
                    next = self.next_simple_path_adapter(current)?;
                }
                if linear_path.is_empty() {
                    self.vertices[index].flags = VISITED;
                    break;
                }
                let back = linear_path.last().unwrap().id;
                if back != index && !locks[back] {
                    locks[back] = true;
                } else if back != index && back > index {
                    locks[index] = false;
                    break;
                }
                let mut new_length = self.length(adapter);
                let mut new_depth = self.total_depth(adapter);
                self.vertices[index].flags = VISITED;
                for &vertex in &linear_path {
                    new_length += self.length(vertex);
                    new_depth += self.total_depth(vertex);
                    if self.canonical_id(vertex) != self.canonical_id(adapter) {
                        self.vertices[vertex.id].flags = DELETED;
                    }
                }
                let last = *linear_path.last().unwrap();
                let new_start = self.b(adapter);
                let new_reverse_end = self.re(adapter);
                let new_reverse_start = self.rb(last);
                let new_end = self.e(last);
                self.vertices[index].strands = [
                    StrandInfo {
                        begin: new_start,
                        end: new_end,
                    },
                    StrandInfo {
                        begin: new_reverse_start,
                        end: new_reverse_end,
                    },
                ];
                self.vertices[index].length = new_length;
                self.vertices[index].total_depth = new_depth;
                self.vertices[index].revision += 1;
                self.vertices[index].is_palindrome = new_start == new_reverse_start;
                if set_changed {
                    self.vertices[index].is_changed = true;
                }
                break;
            }
        }
        Ok(())
    }

    fn refresh_loops_serial(&mut self, set_changed: bool) -> Result<(), String> {
        for index in 0..self.vertices.len() {
            let adapter = self.make_vertex_adapter(index, 0);
            if self.is_standalone(adapter) || self.vertices[index].flags != 0 {
                continue;
            }
            let mut length = self.length(adapter);
            let mut depth = self.total_depth(adapter);
            let mut next = adapter;
            loop {
                next = self
                    .next_simple_path_adapter(next)?
                    .ok_or_else(|| format!("broken unitig loop at vertex {index}"))?;
                if self.b(next) == self.b(adapter) {
                    break;
                }
                if self.canonical_id(next) != self.canonical_id(adapter) {
                    self.vertices[next.id].flags = DELETED;
                }
                length += self.length(next);
                depth += self.total_depth(next);
            }
            let new_start = self.b(adapter);
            let new_end = self
                .sdbg
                .prev_simple_path_edge(new_start)
                .ok_or_else(|| format!("missing loop predecessor at vertex {index}"))?;
            let new_reverse_end = self.re(adapter);
            let new_reverse_start = self
                .sdbg
                .next_simple_path_edge(new_reverse_end)
                .ok_or_else(|| format!("missing reverse loop successor at vertex {index}"))?;
            self.vertices[index].strands = [
                StrandInfo {
                    begin: new_start,
                    end: new_end,
                },
                StrandInfo {
                    begin: new_reverse_start,
                    end: new_reverse_end,
                },
            ];
            self.vertices[index].length = length;
            self.vertices[index].total_depth = depth;
            self.vertices[index].revision += 1;
            self.vertices[index].is_looped = true;
            self.vertices[index].is_palindrome = new_start == new_reverse_start;
            if set_changed {
                self.vertices[index].is_changed = true;
            }
        }
        Ok(())
    }

    #[cfg(test)]
    fn refresh_serial(&mut self, set_changed: bool) -> Result<(), String> {
        self.refresh_disconnected_serial()?;
        for index in 0..self.vertices.len() {
            if !self.vertices[index].to_delete {
                continue;
            }
            self.vertices[index].flags = DELETED;
            let initial = self.make_vertex_adapter(index, 0);
            if self.is_standalone(initial) {
                continue;
            }
            for strand in 0..2 {
                let adapter = self.make_vertex_adapter(index, strand);
                let mut current = self.e(adapter);
                for _ in 1..self.length(adapter) {
                    let previous = self
                        .sdbg
                        .unique_prev_edge(current)
                        .ok_or_else(|| format!("missing edge while deleting unitig {index}"))?;
                    self.invalidate_edge(current);
                    current = previous;
                }
                if current != self.b(adapter) {
                    return Err(format!("invalid path while deleting unitig {index}"));
                }
                self.invalidate_edge(current);
                if self.is_palindrome(adapter) {
                    break;
                }
            }
        }

        if !self.traversal_valid {
            self.traversal = self.sdbg.build_traversal_cache(self.n_threads)?;
            self.traversal_valid = true;
            self.traversal_dirty.fill(false);
            self.traversal_builds += 1;
        }
        let mut locks = vec![false; self.vertices.len()];
        for index in 0..self.vertices.len() {
            let initial = self.make_vertex_adapter(index, 0);
            if self.is_standalone(initial) || self.vertices[index].flags & DELETED != 0 {
                continue;
            }
            for strand in 0..2 {
                let adapter = self.make_vertex_adapter(index, strand);
                if self.previous_simple_path_adapter(adapter)?.is_some() {
                    continue;
                }
                if locks[index] {
                    break;
                }
                locks[index] = true;
                let mut linear_path = Vec::new();
                let mut next = self.next_simple_path_adapter(adapter)?;
                while let Some(current) = next {
                    linear_path.push(current);
                    next = self.next_simple_path_adapter(current)?;
                }
                if linear_path.is_empty() {
                    self.vertices[index].flags = VISITED;
                    break;
                }
                let back = linear_path.last().unwrap().id;
                if back != index && !locks[back] {
                    locks[back] = true;
                } else if back != index && back > index {
                    locks[index] = false;
                    break;
                }
                let mut new_length = self.length(adapter);
                let mut new_depth = self.total_depth(adapter);
                self.vertices[index].flags = VISITED;
                for &vertex in &linear_path {
                    new_length += self.length(vertex);
                    new_depth += self.total_depth(vertex);
                    if self.canonical_id(vertex) != self.canonical_id(adapter) {
                        self.vertices[vertex.id].flags = DELETED;
                    }
                }
                let last = *linear_path.last().unwrap();
                let new_start = self.b(adapter);
                let new_reverse_end = self.re(adapter);
                let new_reverse_start = self.rb(last);
                let new_end = self.e(last);
                self.vertices[index].strands = [
                    StrandInfo {
                        begin: new_start,
                        end: new_end,
                    },
                    StrandInfo {
                        begin: new_reverse_start,
                        end: new_reverse_end,
                    },
                ];
                self.vertices[index].length = new_length;
                self.vertices[index].total_depth = new_depth;
                self.vertices[index].revision += 1;
                self.vertices[index].is_palindrome = new_start == new_reverse_start;
                if set_changed {
                    self.vertices[index].is_changed = true;
                }
                break;
            }
        }

        for index in 0..self.vertices.len() {
            let adapter = self.make_vertex_adapter(index, 0);
            if self.is_standalone(adapter) || self.vertices[index].flags != 0 {
                continue;
            }
            let mut length = self.length(adapter);
            let mut depth = self.total_depth(adapter);
            let mut next = adapter;
            loop {
                next = self
                    .next_simple_path_adapter(next)?
                    .ok_or_else(|| format!("broken unitig loop at vertex {index}"))?;
                if self.b(next) == self.b(adapter) {
                    break;
                }
                if self.canonical_id(next) != self.canonical_id(adapter) {
                    self.vertices[next.id].flags = DELETED;
                }
                length += self.length(next);
                depth += self.total_depth(next);
            }
            let new_start = self.b(adapter);
            let new_end = self
                .sdbg
                .prev_simple_path_edge(new_start)
                .ok_or_else(|| format!("missing loop predecessor at vertex {index}"))?;
            let new_reverse_end = self.re(adapter);
            let new_reverse_start = self
                .sdbg
                .next_simple_path_edge(new_reverse_end)
                .ok_or_else(|| format!("missing reverse loop successor at vertex {index}"))?;
            self.vertices[index].strands = [
                StrandInfo {
                    begin: new_start,
                    end: new_end,
                },
                StrandInfo {
                    begin: new_reverse_start,
                    end: new_reverse_end,
                },
            ];
            self.vertices[index].length = length;
            self.vertices[index].total_depth = depth;
            self.vertices[index].revision += 1;
            self.vertices[index].is_looped = true;
            self.vertices[index].is_palindrome = new_start == new_reverse_start;
            if set_changed {
                self.vertices[index].is_changed = true;
            }
        }

        self.vertices.retain(|vertex| vertex.flags & DELETED == 0);
        self.id_map.fill(NULL_ID);
        for index in 0..self.vertices.len() {
            let adapter = self.make_vertex_adapter(index, 0);
            self.vertices[index].flags = 0;
            self.vertices[index].to_delete = false;
            self.vertices[index].to_disconnect = [false; 2];
            let begin = self.b(adapter) as usize;
            let reverse_begin = self.rb(adapter) as usize;
            self.id_map[begin] = index;
            self.id_map[reverse_begin] = index;
        }
        Ok(())
    }

    fn use_hybrid_cache(edge_count: u64, k: u32) -> bool {
        edge_count <= HYBRID_CACHE_EDGE_LIMIT || k != 21
    }

    fn build_refresh_pool(&self) -> Result<Option<ThreadPool>, String> {
        if self.n_threads == 1 {
            return Ok(None);
        }
        Ok(Some(
            rayon::ThreadPoolBuilder::new()
                .num_threads(self.n_threads)
                .build()
                .map_err(|error| error.to_string())?,
        ))
    }

    pub fn refresh(&mut self, set_changed: bool) -> Result<(), String> {
        let pool = self.build_refresh_pool()?;
        let activity = ParallelActivity::default();
        self.refresh_with_pool(set_changed, pool.as_ref(), &activity)
    }

    pub(crate) fn refresh_with_pool(
        &mut self,
        set_changed: bool,
        pool: Option<&ThreadPool>,
        activity: &ParallelActivity,
    ) -> Result<(), String> {
        self.refresh_disconnected_with_pool(pool, activity)?;
        let candidates = (0..self.vertices.len())
            .filter(|&index| self.vertices[index].to_delete)
            .collect::<Vec<_>>();
        let discoveries = indexed_map(pool, activity, candidates.len(), |candidate| {
            self.discover_deletion(candidates[candidate])
        })?;
        for (index, edges) in candidates.into_iter().zip(discoveries) {
            self.vertices[index].flags = DELETED;
            for edge in edges {
                self.invalidate_edge(edge);
            }
        }

        if !self.traversal_valid && !Self::use_hybrid_cache(self.sdbg.size(), self.sdbg.k()) {
            self.traversal = if let Some(pool) = pool {
                self.sdbg.build_traversal_cache_with_pool(pool)?
            } else {
                self.sdbg.build_traversal_cache(self.n_threads)?
            };
            self.traversal_valid = true;
            self.traversal_dirty.fill(false);
            #[cfg(test)]
            {
                self.traversal_builds += 1;
            }
        }
        self.refresh_linear_serial(set_changed)?;
        self.refresh_loops_serial(set_changed)?;

        self.vertices.retain(|vertex| vertex.flags & DELETED == 0);
        self.id_map.fill(NULL_ID);
        for index in 0..self.vertices.len() {
            let adapter = self.make_vertex_adapter(index, 0);
            self.vertices[index].flags = 0;
            self.vertices[index].to_delete = false;
            self.vertices[index].to_disconnect = [false; 2];
            let begin = self.b(adapter) as usize;
            let reverse_begin = self.rb(adapter) as usize;
            self.id_map[begin] = index;
            self.id_map[reverse_begin] = index;
        }
        Ok(())
    }

    fn discover_deletion(&self, index: usize) -> Result<Vec<u64>, String> {
        let initial = self.make_vertex_adapter(index, 0);
        if self.is_standalone(initial) {
            return Ok(Vec::new());
        }
        let mut edges = Vec::new();
        for strand in 0..2 {
            let adapter = self.make_vertex_adapter(index, strand);
            let mut current = self.e(adapter);
            for _ in 1..self.length(adapter) {
                let previous = self
                    .sdbg
                    .unique_prev_edge(current)
                    .ok_or_else(|| format!("missing edge while deleting unitig {index}"))?;
                edges.push(current);
                current = previous;
            }
            if current != self.b(adapter) {
                return Err(format!("invalid path while deleting unitig {index}"));
            }
            edges.push(current);
            if self.is_palindrome(adapter) {
                break;
            }
        }
        Ok(edges)
    }

    pub fn vertex_to_dna_string(&self, adapter: VertexAdapter) -> Result<String, String> {
        let adapter = self.unique_format(adapter);
        if let Some(sequence) = &self.vertices[adapter.id].k1_sequence {
            return if adapter.strand == 1 {
                reverse_k1_sequence(sequence)
            } else {
                Ok(sequence.clone())
            };
        }
        let mut label = Vec::with_capacity(self.k() as usize + self.length(adapter) as usize);
        let mut current = self.e(adapter);
        for _ in 1..self.length(adapter) {
            label.push(base_ascii(self.sdbg.get_w(current))?);
            current = self.previous_hybrid_edge(current).ok_or_else(|| {
                format!("broken unitig path while decoding vertex {}", adapter.id)
            })?;
        }
        label.push(base_ascii(self.sdbg.get_w(current))?);
        if current != self.b(adapter) {
            return Err(format!(
                "unitig path ended at edge {current}, expected {}",
                self.b(adapter)
            ));
        }
        for base in self.sdbg.get_label(self.b(adapter)).into_iter().rev() {
            label.push(base_ascii(base)?);
        }
        label.reverse();
        String::from_utf8(label).map_err(|error| error.to_string())
    }
}

fn reverse_k1_sequence(sequence: &str) -> Result<String, String> {
    sequence
        .bytes()
        .rev()
        .map(|base| {
            let base = match base {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => return Err("invalid base in k=1 sequence".to_string()),
            };
            Ok(base)
        })
        .collect::<Result<Vec<_>, String>>()
        .and_then(|sequence| String::from_utf8(sequence).map_err(|error| error.to_string()))
}

fn base_ascii(base: u8) -> Result<u8, String> {
    let normalized = if base > 4 { base - 4 } else { base };
    if (1..=4).contains(&normalized) {
        Ok(b"ACGT"[normalized as usize - 1])
    } else {
        Err(format!("invalid DNA base code {base}"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::contig_output::output_contigs;
    use crate::read_lib::SequenceLibCollection;
    use crate::read_to_sdbg::{Read2SdbgOptions, run as run_read2sdbg};
    use crate::seq_to_sdbg::ParallelActivity;
    use rayon::ThreadPoolBuilder;
    use std::collections::HashMap;
    use std::fmt::Write as _;
    use std::fs;
    use std::io::Write as _;
    use std::path::{Path, PathBuf};

    struct TestDir(PathBuf);

    impl Drop for TestDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn dense_id_map_matches_legacy_hash_lookup() {
        let temp =
            std::env::temp_dir().join(format!("megahit-dense-unitig-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let library = temp.join("library");
        let fasta = temp.join("reads.fa");
        let config = temp.join("reads.lib");
        let mut input = String::new();
        for index in 0..10 {
            input.push_str(&format!(">main-{index}\nTTGACCGTAGCTGACAGCTATGGACCATGCA\n"));
        }
        input.push_str(">alternate\nTTGACCGTAGCTGACGGCTATGGACCATGCA\n");
        fs::write(&fasta, input).unwrap();
        fs::write(&config, format!("test\nse {}\n", fasta.display())).unwrap();
        SequenceLibCollection::build(&config, &library).unwrap();
        let prefix = temp.join("graph");
        run_read2sdbg(&Read2SdbgOptions {
            k: 9,
            solid_threshold: 1,
            host_mem: 1_000_000_000.0,
            n_threads: 1,
            read_lib_file: library,
            output_prefix: prefix.clone(),
            mem_flag: 1,
            need_mercy: false,
        })
        .unwrap();
        let mut graph =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 1).unwrap();

        for rebuild in [false, true] {
            if rebuild {
                graph.refresh(false).unwrap();
            }
            assert_eq!(size_of_val(&graph.id_map), size_of::<Vec<usize>>());
            let mut legacy = HashMap::new();
            for index in 0..graph.vertices.len() {
                let adapter = graph.make_vertex_adapter(index, 0);
                legacy.insert(graph.b(adapter), index);
                legacy.insert(graph.rb(adapter), index);
            }
            for edge in 0..graph.sdbg.size() {
                let dense = graph.id_map.get(edge as usize).copied().unwrap_or(NULL_ID);
                let expected = legacy.get(&edge).copied().unwrap_or(NULL_ID);
                assert_eq!(dense, expected, "rebuild={rebuild}, edge={edge}");
                if expected != NULL_ID {
                    assert_eq!(
                        graph.adapter_for_sdbg_edge(edge).unwrap().id,
                        expected,
                        "orientation lookup failed for edge {edge}"
                    );
                }
            }
            assert!(graph.id_map.get(graph.sdbg.size() as usize).is_none());
        }
    }

    #[test]
    fn repeated_invalidations_hybrid_lookup_matches_rebuild_without_rebuilding() {
        let temp =
            std::env::temp_dir().join(format!("megahit-hybrid-unitig-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let mut reads = (0..10)
            .map(|_| b"TTGACCGTAGCTGACAGCTATGGACCATGCA".to_vec())
            .collect::<Vec<_>>();
        reads.push(b"TTGACCGTAGCTGACGGCTATGGACCATGCA".to_vec());
        let prefix = build_refresh_graph(&temp, &reads, 9);
        let mut rebuild =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 1).unwrap();
        let mut hybrid =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 1).unwrap();
        let adapter = rebuild.make_vertex_adapter(0, 0);
        let edge = rebuild.b(adapter);
        rebuild.invalidate_edge(edge);
        hybrid.invalidate_edge(edge);

        for round in 0..3 {
            rebuild.invalidate_edge(edge);
            hybrid.invalidate_edge(edge);
            rebuild.refresh_serial(false).unwrap();
            hybrid
                .refresh_with_pool(false, None, &ParallelActivity::default())
                .unwrap();
            assert!(rebuild.traversal_valid);
            assert_eq!(rebuild.traversal_builds, round + 2);
            assert!(!hybrid.traversal_valid, "round {round} rebuilt the cache");
            assert_eq!(
                hybrid.traversal_builds, 1,
                "round {round} called the full builder"
            );
            assert_same_graph_records(&rebuild, &hybrid);
        }
    }

    #[test]
    fn cache_policy_rebuilds_only_measured_large_initial_graph() {
        assert!(UnitigGraph::use_hybrid_cache(12_729_013, 21));
        assert!(UnitigGraph::use_hybrid_cache(16_000_000, 21));
        assert!(!UnitigGraph::use_hybrid_cache(16_000_001, 21));
        assert!(!UnitigGraph::use_hybrid_cache(31_674_747, 21));
        assert!(UnitigGraph::use_hybrid_cache(31_674_747, 29));
        assert!(UnitigGraph::use_hybrid_cache(47_000_000, 119));
    }

    #[test]
    fn invalidated_edges_never_follow_stale_cached_links() {
        let temp =
            std::env::temp_dir().join(format!("megahit-hybrid-stale-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let mut reads = (0..10)
            .map(|_| b"TTGACCGTAGCTGACAGCTATGGACCATGCA".to_vec())
            .collect::<Vec<_>>();
        reads.push(b"TTGACCGTAGCTGACGGCTATGGACCATGCA".to_vec());
        let prefix = build_refresh_graph(&temp, &reads, 9);
        let mut graph =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 1).unwrap();
        let (source, target) = (0..graph.sdbg.size())
            .find_map(|edge| graph.traversal.next(edge).map(|next| (edge, next)))
            .expect("fixture has no cached next link");
        graph.invalidate_edge(target);
        assert_ne!(graph.next_hybrid_edge(source), Some(target));
        graph.invalidate_edge(source);
        assert_eq!(graph.next_hybrid_edge(source), None);

        let (source, target) = (0..graph.sdbg.size())
            .find_map(|edge| {
                graph
                    .traversal
                    .previous(edge)
                    .map(|previous| (edge, previous))
            })
            .expect("fixture has no cached previous link");
        graph.invalidate_edge(target);
        assert_ne!(graph.previous_hybrid_edge(source), Some(target));
        graph.invalidate_edge(source);
        assert_eq!(graph.previous_hybrid_edge(source), None);
    }

    #[test]
    fn unaffected_cached_miss_does_not_use_live_lookup() {
        let temp =
            std::env::temp_dir().join(format!("megahit-hybrid-unaffected-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let prefix = build_refresh_graph(&temp, &many_vertex_reads(), 9);
        let mut graph =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 1).unwrap();
        let invalidated = (0..graph.sdbg.size())
            .find(|&edge| graph.sdbg.is_valid_edge(edge))
            .unwrap();
        let outgoing = graph.sdbg.outgoing_edges(invalidated).1.to_vec();
        let incoming = graph.sdbg.incoming_edges(invalidated).1.to_vec();
        let mut neighbors = outgoing.clone();
        neighbors.extend(incoming.iter().copied());
        for affected in outgoing {
            neighbors.extend(graph.sdbg.incoming_edges(affected).1);
        }
        for affected in incoming {
            neighbors.extend(graph.sdbg.outgoing_edges(affected).1);
        }
        graph.invalidate_edge(invalidated);
        let source = (0..graph.sdbg.size())
            .find(|&edge| {
                graph.sdbg.is_valid_edge(edge)
                    && edge != invalidated
                    && !neighbors.contains(&edge)
                    && graph.traversal.next(edge).is_none()
            })
            .expect("fixture has no unaffected cached miss");
        let lookups = graph
            .live_lookups
            .load(std::sync::atomic::Ordering::Relaxed);
        assert_eq!(graph.next_hybrid_edge(source), None);
        assert_eq!(
            graph
                .live_lookups
                .load(std::sync::atomic::Ordering::Relaxed),
            lookups
        );
    }

    #[test]
    fn many_vertex_refresh_matches_serial_and_uses_workers() {
        let temp =
            std::env::temp_dir().join(format!("megahit-refresh-parallel-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let reads = many_vertex_reads();
        let prefix = build_refresh_graph(&temp, &reads, 9);
        let mut serial =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 4).unwrap();
        let mut parallel =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 4).unwrap();
        assert!(
            serial.size() > 500,
            "fixture has only {} vertices",
            serial.size()
        );
        assert_same_graph(&serial, &parallel);

        let pool = ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let activity = ParallelActivity::default();
        for round in 0..3 {
            let (serial_deleted, serial_disconnected) = mark_refresh_mutations(&mut serial, round);
            let (parallel_deleted, parallel_disconnected) =
                mark_refresh_mutations(&mut parallel, round);
            assert_eq!(
                (serial_deleted, serial_disconnected),
                (parallel_deleted, parallel_disconnected)
            );
            if round == 0 {
                assert!(serial_deleted > 10);
                assert!(
                    serial_disconnected > 0,
                    "fixture did not exercise disconnection"
                );
            }
            serial
                .refresh_with_pool(true, None, &ParallelActivity::default())
                .unwrap();
            parallel
                .refresh_with_pool(true, Some(&pool), &activity)
                .unwrap();
            assert_same_graph(&serial, &parallel);
        }
        assert!(activity.peak() > 1, "refresh used only one worker");
    }

    #[test]
    fn many_vertex_constructor_matches_serial_and_uses_workers() {
        let temp = std::env::temp_dir().join(format!(
            "megahit-constructor-parallel-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let prefix = build_refresh_graph(&temp, &many_vertex_reads(), 9);
        let mut serial = UnitigGraph::new_with_pool(
            Sdbg::load_from_file(&prefix).unwrap(),
            4,
            None,
            &ParallelActivity::default(),
        )
        .unwrap();
        let pool = ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let activity = ParallelActivity::default();
        let mut parallel = UnitigGraph::new_with_pool(
            Sdbg::load_from_file(&prefix).unwrap(),
            4,
            Some(&pool),
            &activity,
        )
        .unwrap();
        assert!(serial.size() > 500);
        assert!(activity.peak() > 1, "constructor used only one worker");
        assert_same_graph(&serial, &parallel);

        assert_eq!(
            mark_refresh_mutations(&mut serial, 0),
            mark_refresh_mutations(&mut parallel, 0)
        );
        serial
            .refresh_with_pool(true, None, &ParallelActivity::default())
            .unwrap();
        parallel
            .refresh_with_pool(true, Some(&pool), &ParallelActivity::default())
            .unwrap();
        assert_same_graph(&serial, &parallel);
    }

    #[test]
    fn constructor_palindrome_and_loop_match_serial() {
        let temp = std::env::temp_dir().join(format!(
            "megahit-constructor-special-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let pool = ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for (name, records, data, is_loop) in [
            ("palindrome", TOY_RECORDS, TOY_DATA, false),
            ("loop", LOOP_RECORDS, LOOP_DATA, true),
        ] {
            let prefix = temp.join(name);
            write_refresh_sdbg(&prefix, records, data);
            let serial = UnitigGraph::new_with_pool(
                Sdbg::load_from_file(&prefix).unwrap(),
                4,
                None,
                &ParallelActivity::default(),
            )
            .unwrap();
            let parallel = UnitigGraph::new_with_pool(
                Sdbg::load_from_file(&prefix).unwrap(),
                4,
                Some(&pool),
                &ParallelActivity::default(),
            )
            .unwrap();
            assert_eq!(serial.size(), 1);
            let adapter = serial.make_vertex_adapter(0, 0);
            assert_eq!(serial.is_loop(adapter), is_loop);
            assert_eq!(serial.is_palindrome(adapter), !is_loop);
            assert_same_graph(&serial, &parallel);
        }
    }

    #[test]
    fn constructor_short_k_matches_serial() {
        let temp = std::env::temp_dir().join(format!(
            "megahit-constructor-short-k-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let pool = ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for (k, left_bucket, right_bucket, data) in [
            (1, 16384, 32768, "12011301"),
            (3, 0, 64512, "11011401"),
            (5, 21824, 43648, "12011301"),
            (7, 21844, 43688, "12011301"),
        ] {
            let prefix = temp.join(format!("k{k}"));
            let records = format!("{left_bucket} 0 0 1 0 0\n{right_bucket} 0 2 1 0 0");
            write_short_k_sdbg(&prefix, k, &records, data);
            let serial = UnitigGraph::new_with_pool(
                Sdbg::load_from_file(&prefix).unwrap(),
                4,
                None,
                &ParallelActivity::default(),
            )
            .unwrap();
            let parallel = UnitigGraph::new_with_pool(
                Sdbg::load_from_file(&prefix).unwrap(),
                4,
                Some(&pool),
                &ParallelActivity::default(),
            )
            .unwrap();
            assert_same_graph(&serial, &parallel);
        }
    }

    #[test]
    fn k1_constructor_stops_at_branches_and_handles_dense_ids_and_self_loops() {
        let temp =
            std::env::temp_dir().join(format!("megahit-k1-constructor-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let branch_temp = temp.join("branch");
        fs::create_dir(&branch_temp).unwrap();
        let reads = [
            b"ACGA".to_vec(),
            b"ACGA".to_vec(),
            b"ACTA".to_vec(),
            b"ACTA".to_vec(),
        ];
        let prefix = build_refresh_graph(&branch_temp, &reads, 1);
        let graph =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 2).unwrap();
        assert_eq!(graph.size(), 5);
        let mut palindromes = 0;
        for index in 0..graph.size() {
            let adapter = graph.make_vertex_adapter(index, 0);
            palindromes += usize::from(graph.is_palindrome(adapter));
            for strand in 0..2 {
                let adapter = graph.make_vertex_adapter(index, strand);
                let begin = graph.b(adapter) as usize;
                let reverse_begin = graph.rb(adapter) as usize;
                assert_eq!(graph.id_map[begin], index);
                assert_eq!(graph.id_map[reverse_begin], index);
                assert_eq!(graph.adapter_for_sdbg_edge(begin as u64).unwrap().id, index);
                assert_eq!(
                    graph
                        .adapter_for_sdbg_edge(reverse_begin as u64)
                        .unwrap()
                        .id,
                    index
                );
            }
        }
        assert_eq!(palindromes, 2);

        let loop_temp = temp.join("loop");
        fs::create_dir(&loop_temp).unwrap();
        let prefix = build_refresh_graph(&loop_temp, &[b"AAAA".to_vec(), b"AAAA".to_vec()], 1);
        let graph =
            UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 2).unwrap();
        assert_eq!(graph.size(), 1);
        assert!(graph.is_loop(graph.make_vertex_adapter(0, 0)));
    }

    #[test]
    fn constructor_k255_many_vertices_matches_serial_and_uses_workers() {
        let temp =
            std::env::temp_dir().join(format!("megahit-constructor-k255-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let mut state = 0x4d59_5df4_d0f3_3173_u64;
        let reads = (0..128)
            .map(|_| {
                (0..300)
                    .map(|_| {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        b"ACGT"[(state >> 62) as usize]
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let prefix = build_refresh_graph(&temp, &reads, 255);
        let serial = UnitigGraph::new_with_pool(
            Sdbg::load_from_file(&prefix).unwrap(),
            4,
            None,
            &ParallelActivity::default(),
        )
        .unwrap();
        let pool = ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let activity = ParallelActivity::default();
        let parallel = UnitigGraph::new_with_pool(
            Sdbg::load_from_file(&prefix).unwrap(),
            4,
            Some(&pool),
            &activity,
        )
        .unwrap();
        assert!(serial.size() > 50);
        assert!(
            activity.peak() > 1,
            "k=255 constructor used only one worker"
        );
        assert_same_graph(&serial, &parallel);
    }

    #[test]
    fn refresh_palindrome_and_loop_discovery_match_serial() {
        let temp =
            std::env::temp_dir().join(format!("megahit-refresh-special-{}", std::process::id()));
        let _ = fs::remove_dir_all(&temp);
        fs::create_dir(&temp).unwrap();
        let _guard = TestDir(temp.clone());
        let pool = ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for (name, records, data, is_loop) in [
            ("palindrome", TOY_RECORDS, TOY_DATA, false),
            ("loop", LOOP_RECORDS, LOOP_DATA, true),
        ] {
            let prefix = temp.join(name);
            write_refresh_sdbg(&prefix, records, data);
            let mut serial =
                UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 4).unwrap();
            let mut parallel =
                UnitigGraph::new_with_threads(Sdbg::load_from_file(&prefix).unwrap(), 4).unwrap();
            assert_eq!(serial.size(), 1);
            let adapter = serial.make_vertex_adapter(0, 0);
            assert_eq!(serial.is_loop(adapter), is_loop);
            assert_eq!(serial.is_palindrome(adapter), !is_loop);
            assert_same_graph(&serial, &parallel);
            if is_loop {
                serial.vertices[0].is_looped = false;
                parallel.vertices[0].is_looped = false;
            } else {
                assert!(serial.set_to_delete(adapter));
                assert!(parallel.set_to_delete(adapter));
            }
            serial
                .refresh_with_pool(true, None, &ParallelActivity::default())
                .unwrap();
            parallel
                .refresh_with_pool(true, Some(&pool), &ParallelActivity::default())
                .unwrap();
            assert_same_graph(&serial, &parallel);
        }
    }

    fn build_refresh_graph(temp: &Path, reads: &[Vec<u8>], k: usize) -> PathBuf {
        let library = temp.join("library");
        let fasta = temp.join("reads.fa");
        let config = temp.join("reads.lib");
        let mut input = Vec::new();
        for (index, read) in reads.iter().enumerate() {
            writeln!(input, ">read{index}").unwrap();
            input.extend_from_slice(read);
            input.push(b'\n');
        }
        fs::write(&fasta, input).unwrap();
        fs::write(&config, format!("test\nse {}\n", fasta.display())).unwrap();
        SequenceLibCollection::build(&config, &library).unwrap();
        let prefix = temp.join("graph");
        run_read2sdbg(&Read2SdbgOptions {
            k,
            solid_threshold: 1,
            host_mem: 1_000_000_000.0,
            n_threads: 1,
            read_lib_file: library,
            output_prefix: prefix.clone(),
            mem_flag: 1,
            need_mercy: false,
        })
        .unwrap();
        prefix
    }

    fn many_vertex_reads() -> Vec<Vec<u8>> {
        let mut state = 0x4d59_5df4_d0f3_3173_u64;
        let mut reads = (0..1100)
            .map(|_| {
                (0..24)
                    .map(|_| {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        b"ACGT"[(state >> 62) as usize]
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        reads.extend((0..10).map(|_| b"TTGACCGTAGCTGACAGCTATGGACCATGCA".to_vec()));
        reads.push(b"TTGACCGTAGCTGACGGCTATGGACCATGCA".to_vec());
        reads
    }

    fn mark_refresh_mutations(graph: &mut UnitigGraph, round: usize) -> (usize, usize) {
        let mut deleted = 0;
        let mut disconnected = 0;
        for index in 0..graph.size() {
            let adapter = graph.make_vertex_adapter(index, 0);
            if (index + round) % 13 == 0 {
                deleted += usize::from(graph.set_to_delete(adapter));
            } else if !graph.is_standalone(adapter)
                && !graph.is_palindrome(adapter)
                && graph.length(adapter) > 2
            {
                if (index + round) % 5 == 0 {
                    disconnected += usize::from(graph.set_to_disconnect(adapter));
                }
                if (index + round) % 20 == 0 {
                    disconnected += usize::from(graph.set_to_disconnect(adapter.reversed()));
                }
            }
        }
        (deleted, disconnected)
    }

    fn assert_same_graph(serial: &UnitigGraph, parallel: &UnitigGraph) {
        assert_same_graph_with_cache(serial, parallel, true);
    }

    fn assert_same_graph_records(serial: &UnitigGraph, parallel: &UnitigGraph) {
        assert_same_graph_with_cache(serial, parallel, false);
    }

    fn assert_same_graph_with_cache(
        serial: &UnitigGraph,
        parallel: &UnitigGraph,
        compare_cache: bool,
    ) {
        assert_eq!(serial.vertices.len(), parallel.vertices.len());
        for (index, (a, b)) in serial.vertices.iter().zip(&parallel.vertices).enumerate() {
            for strand in 0..2 {
                assert_eq!(
                    a.strands[strand].begin, b.strands[strand].begin,
                    "vertex {index} strand {strand} begin"
                );
                assert_eq!(
                    a.strands[strand].end, b.strands[strand].end,
                    "vertex {index} strand {strand} end"
                );
            }
            assert_eq!(a.length, b.length, "vertex {index} length");
            assert_eq!(a.total_depth, b.total_depth, "vertex {index} depth");
            assert_eq!(a.is_looped, b.is_looped, "vertex {index} loop");
            assert_eq!(
                a.is_palindrome, b.is_palindrome,
                "vertex {index} palindrome"
            );
            assert_eq!(a.is_changed, b.is_changed, "vertex {index} changed");
            assert_eq!(a.flags, b.flags, "vertex {index} flags");
            assert_eq!(a.to_delete, b.to_delete, "vertex {index} delete");
            assert_eq!(
                a.to_disconnect, b.to_disconnect,
                "vertex {index} disconnect"
            );
            assert_eq!(a.revision, b.revision, "vertex {index} revision");
        }
        assert_eq!(serial.id_map, parallel.id_map);
        assert_eq!(serial.sdbg.size(), parallel.sdbg.size());
        for edge in 0..serial.sdbg.size() {
            assert_eq!(
                serial.sdbg.is_valid_edge(edge),
                parallel.sdbg.is_valid_edge(edge),
                "edge {edge} validity"
            );
            if compare_cache {
                assert_eq!(serial.traversal_valid, parallel.traversal_valid);
                assert_eq!(
                    serial.traversal.next(edge),
                    parallel.traversal.next(edge),
                    "edge {edge} next"
                );
                assert_eq!(
                    serial.traversal.previous(edge),
                    parallel.traversal.previous(edge),
                    "edge {edge} previous"
                );
            }
        }
        for index in 0..serial.size() {
            for strand in 0..2 {
                let a = serial.make_vertex_adapter(index, strand);
                let b = parallel.make_vertex_adapter(index, strand);
                assert_eq!(
                    serial.vertex_to_dna_string(a),
                    parallel.vertex_to_dna_string(b)
                );
            }
        }
        let mut serial_records = Vec::new();
        let mut parallel_records = Vec::new();
        output_contigs(serial, &mut serial_records, None, false, 0).unwrap();
        output_contigs(parallel, &mut parallel_records, None, false, 0).unwrap();
        assert_eq!(serial_records, parallel_records);
    }

    fn write_refresh_sdbg(prefix: &Path, records: &str, data_hex: &str) {
        let mut metadata =
            String::from("k 9\nwords_per_tip_label 1\nnum_buckets 65536\nnum_files 1\n");
        for line in records.lines() {
            metadata.push_str(line);
            metadata.push('\n');
        }
        let null = usize::MAX.to_string();
        for _ in records.lines().count()..65536 {
            writeln!(metadata, "{null} {null} 0 0 0 0").unwrap();
        }
        let mut path = prefix.as_os_str().to_os_string();
        path.push(".sdbg_info");
        fs::write(&path, metadata).unwrap();
        let mut path = prefix.as_os_str().to_os_string();
        path.push(".sdbg.0");
        let data = data_hex
            .as_bytes()
            .chunks_exact(2)
            .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
            .collect::<Vec<_>>();
        fs::write(path, data).unwrap();
    }

    fn write_short_k_sdbg(prefix: &Path, k: usize, records: &str, data_hex: &str) {
        let mut metadata =
            format!("k {k}\nwords_per_tip_label 1\nnum_buckets 65536\nnum_files 1\n");
        for line in records.lines() {
            metadata.push_str(line);
            metadata.push('\n');
        }
        let null = usize::MAX.to_string();
        for _ in records.lines().count()..65536 {
            writeln!(metadata, "{null} {null} 0 0 0 0").unwrap();
        }
        let mut path = prefix.as_os_str().to_os_string();
        path.push(".sdbg_info");
        fs::write(&path, metadata).unwrap();
        let mut path = prefix.as_os_str().to_os_string();
        path.push(".sdbg.0");
        let data = data_hex
            .as_bytes()
            .chunks_exact(2)
            .map(|pair| u8::from_str_radix(std::str::from_utf8(pair).unwrap(), 16).unwrap())
            .collect::<Vec<_>>();
        fs::write(path, data).unwrap();
    }

    const TOY_RECORDS: &str = "64080 0 0 2 1 0
59715 0 8 1 0 0
58618 0 10 1 0 0
42254 0 12 1 0 0
37945 0 14 1 0 0
37865 0 16 1 0 0
20708 0 18 1 0 0
20389 0 20 1 0 0
17299 0 22 1 0 0
16020 0 24 1 0 0
14654 0 26 1 0 0
3663 0 28 1 0 0";
    const TOY_DATA: &str = "2104000050fa100414041104140413041404130413041204120411041202";
    const LOOP_RECORDS: &str = "58569 0 0 1 0 0
58476 0 2 1 0 0
52806 0 4 1 0 0
51662 0 6 1 0 0
51654 0 8 1 0 0
50916 0 10 1 0 0
47410 0 12 1 0 0
45683 0 14 1 0 0
40164 0 16 1 0 0
40046 0 18 1 0 0
37671 0 20 1 0 0
37298 0 22 1 0 0
29585 0 24 1 0 0
29113 0 26 1 0 0
28236 0 28 1 0 0
27804 0 30 1 0 0
19612 0 32 1 0 0
18121 0 34 1 0 0
14619 0 36 1 0 0
12913 0 38 1 0 0
10041 0 40 1 0 0
10011 0 42 1 0 0
7059 0 44 1 0 0
6951 0 46 1 0 0";
    const LOOP_DATA: &str = "130111011201130111011201120112011101110114011401130113011101110113011301140112011401140114011201";
}
