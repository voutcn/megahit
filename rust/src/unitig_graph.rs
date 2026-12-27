use crate::sdbg::Sdbg;
use std::collections::BTreeMap;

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
        }
    }
}

pub struct UnitigGraph {
    sdbg: Sdbg,
    vertices: Vec<Vertex>,
    id_map: BTreeMap<u64, usize>,
}

impl UnitigGraph {
    pub fn new(mut sdbg: Sdbg) -> Result<Self, String> {
        let mut locks = vec![false; sdbg.size() as usize];
        let mut vertices = Vec::new();

        for edge in 0..sdbg.size() {
            if locks[edge as usize]
                || !sdbg.is_valid_edge(edge)
                || sdbg.next_simple_path_edge(edge).is_some()
            {
                continue;
            }
            locks[edge as usize] = true;
            let mut will_be_added = true;
            let mut current = edge;
            let mut depth = u64::from(sdbg.edge_multiplicity(edge));
            let mut length = 1_u32;
            while let Some(previous) = sdbg.prev_simple_path_edge(current) {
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
                while let Some(next) = sdbg.next_simple_path_edge(reverse_current) {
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
                current = sdbg
                    .prev_simple_path_edge(current)
                    .ok_or_else(|| format!("unterminated simple-path loop at edge {current}"))?;
            }
            if current != edge {
                return Err(format!("invalid simple-path loop at edge {edge}"));
            }
            if !reverse_marked {
                let start = sdbg
                    .next_simple_path_edge(edge)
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
        let mut graph = Self {
            sdbg,
            vertices,
            id_map: BTreeMap::new(),
        };
        for index in 0..graph.vertices.len() {
            let adapter = graph.make_vertex_adapter(index, 0);
            graph.id_map.insert(graph.b(adapter), index);
            graph.id_map.insert(graph.rb(adapter), index);
        }
        Ok(graph)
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
        let id = self
            .id_map
            .get(&edge)
            .copied()
            .ok_or_else(|| format!("SdBG edge {edge} has no unitig vertex"))?;
        let mut adapter = self.make_vertex_adapter(id, 0);
        if self.b(adapter) != edge {
            adapter = adapter.reversed();
        }
        Ok(adapter)
    }

    pub fn next_adapters(&self, adapter: VertexAdapter) -> Result<Vec<VertexAdapter>, String> {
        self.sdbg
            .outgoing_edges(self.e(adapter))
            .1
            .into_iter()
            .map(|edge| self.adapter_for_sdbg_edge(edge))
            .collect()
    }

    pub fn previous_adapters(&self, adapter: VertexAdapter) -> Result<Vec<VertexAdapter>, String> {
        Ok(self
            .next_adapters(adapter.reversed())?
            .into_iter()
            .map(VertexAdapter::reversed)
            .collect())
    }

    pub fn out_degree(&self, adapter: VertexAdapter) -> usize {
        self.sdbg.outgoing_edges(self.e(adapter)).1.len()
    }

    pub fn in_degree(&self, adapter: VertexAdapter) -> usize {
        self.out_degree(adapter.reversed())
    }

    fn next_simple_path_adapter(
        &self,
        adapter: VertexAdapter,
    ) -> Result<Option<VertexAdapter>, String> {
        self.sdbg
            .next_simple_path_edge(self.e(adapter))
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

    pub fn refresh_disconnected(&mut self) -> Result<(), String> {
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
                self.sdbg.set_invalid_edge(old_start);
                self.sdbg.set_invalid_edge(old_reverse_end);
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
                self.sdbg.set_invalid_edge(old_reverse_start);
                self.sdbg.set_invalid_edge(old_end);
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
            self.vertices[index].is_palindrome = new_start == new_reverse_start;
            if disconnect[0] {
                self.id_map.remove(&old_start);
                self.id_map.insert(new_start, index);
            }
            if disconnect[1] {
                self.id_map.remove(&old_reverse_start);
                self.id_map.insert(new_reverse_start, index);
            }
        }
        Ok(())
    }

    pub fn refresh(&mut self, set_changed: bool) -> Result<(), String> {
        self.refresh_disconnected()?;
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
                    self.sdbg.set_invalid_edge(current);
                    current = previous;
                }
                if current != self.b(adapter) {
                    return Err(format!("invalid path while deleting unitig {index}"));
                }
                self.sdbg.set_invalid_edge(current);
                if self.is_palindrome(adapter) {
                    break;
                }
            }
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
            self.vertices[index].is_looped = true;
            self.vertices[index].is_palindrome = new_start == new_reverse_start;
            if set_changed {
                self.vertices[index].is_changed = true;
            }
        }

        self.vertices.retain(|vertex| vertex.flags & DELETED == 0);
        for index in 0..self.vertices.len() {
            let adapter = self.make_vertex_adapter(index, 0);
            self.vertices[index].flags = 0;
            self.vertices[index].to_delete = false;
            self.vertices[index].to_disconnect = [false; 2];
            self.id_map.insert(self.b(adapter), index);
            self.id_map.insert(self.rb(adapter), index);
        }
        Ok(())
    }

    pub fn vertex_to_dna_string(&self, adapter: VertexAdapter) -> Result<String, String> {
        let adapter = self.unique_format(adapter);
        let mut label = Vec::with_capacity(self.k() as usize + self.length(adapter) as usize);
        let mut current = self.e(adapter);
        for _ in 1..self.length(adapter) {
            label.push(base_ascii(self.sdbg.get_w(current))?);
            current = self.sdbg.prev_simple_path_edge(current).ok_or_else(|| {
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

fn base_ascii(base: u8) -> Result<u8, String> {
    let normalized = if base > 4 { base - 4 } else { base };
    if (1..=4).contains(&normalized) {
        Ok(b"ACGT"[normalized as usize - 1])
    } else {
        Err(format!("invalid DNA base code {base}"))
    }
}
