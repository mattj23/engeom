use crate::common::hash::HashMap;
use crate::geom2::{BCursor, BoundaryEditor, BoundaryElement2, CompositeCurve2, Segment2};
use crate::{Arc2, Iso2, Point2, Result};
use serde::{Deserialize, Serialize};
// ===============================================================================================
// Boundary data container enum. This holds the information for each node in the boundary data.
// ===============================================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum BData {
    /// A line segment, containing the end point
    Seg((f64, f64)),

    /// An arc, containing the center point, end point, and whether the arc is clockwise
    Arc((f64, f64, f64, f64, bool)),
}

impl BData {
    pub fn end_point(&self) -> Point2 {
        match self {
            BData::Seg((x, y)) => Point2::new(*x, *y),
            BData::Arc((_, _, ex, ey, _)) => Point2::new(*ex, *ey),
        }
    }

    pub fn transform_by(&self, iso: &Iso2) -> BData {
        match self {
            BData::Seg((x, y)) => {
                let p = Point2::new(*x, *y);
                let tp = iso.transform_point(&p);
                BData::Seg((tp.x, tp.y))
            }
            BData::Arc((cx, cy, ex, ey, cw)) => {
                let center = Point2::new(*cx, *cy);
                let end = Point2::new(*ex, *ey);
                let tcenter = iso.transform_point(&center);
                let tend = iso.transform_point(&end);
                // Note: this transformation may not preserve the clockwise-ness of the arc
                BData::Arc((tcenter.x, tcenter.y, tend.x, tend.y, *cw))
            }
        }
    }
}

// ===============================================================================================
//  Boundary data
// ===============================================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BoundaryData2 {
    pub start: Option<Point2>,
    nodes: HashMap<u32, BNode>,
    next_unique_id: u32,
    head_id: u32,
}

impl BoundaryData2 {
    pub fn new_open_xy(x: f64, y: f64) -> Self {
        Self::new_open(Point2::new(x, y))
    }

    pub fn new_open(start: Point2) -> Self {
        Self {
            start: Some(start),
            nodes: HashMap::default(),
            next_unique_id: 0,
            head_id: u32::MAX,
        }
    }

    pub fn new_closed() -> Self {
        Self {
            start: None,
            nodes: HashMap::default(),
            next_unique_id: 0,
            head_id: u32::MAX,
        }
    }

    pub fn transform_by(&mut self, iso: &Iso2) {
        for node in self.nodes.values_mut() {
            node.data = node.data.transform_by(iso);
        }
        if let Some(start) = self.start {
            self.start = Some(iso.transform_point(&start));
        }
    }

    pub fn new_transformed_by(&self, iso: &Iso2) -> Self {
        let mut cloned = self.clone();
        cloned.transform_by(iso);
        cloned
    }

    pub fn get_cursor(&mut self, at_id: Option<u32>) -> BCursor<'_> {
        let node_id = match at_id {
            Some(id) => id,
            None => self.tail_id().unwrap_or(u32::MAX),
        };
        BCursor::new(self, node_id)
    }

    pub fn is_closed(&self) -> bool {
        self.start.is_none()
    }

    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    pub(super) fn insert_first(&mut self, data: BData) -> Result<u32> {
        if !self.is_empty() {
            return Err("Boundary already has a first element".into());
        };

        let id = self.next_unique_id;
        self.next_unique_id = self.next_unique_id.wrapping_add(1);

        self.head_id = id;
        if self.is_closed() {
            let node = BNode::new(id, Some(id), Some(id), data);
            self.nodes.insert(id, node);
        } else {
            let node = BNode::new(id, None, None, data);
            self.nodes.insert(id, node);
        }

        Ok(id)
    }

    pub(super) fn insert_after(&mut self, after_this_id: u32, data: BData) -> Result<u32> {
        if !self.nodes.contains_key(&after_this_id) {
            return Err("Node not found".into());
        }

        let old_next_id = self.nodes[&after_this_id].next_id;

        let new_id = self.next_unique_id;
        self.next_unique_id = self.next_unique_id.wrapping_add(1);

        self.nodes.insert(
            new_id,
            BNode::new(new_id, old_next_id, Some(after_this_id), data),
        );
        self.nodes.get_mut(&after_this_id).unwrap().next_id = Some(new_id);

        if let Some(next_id) = old_next_id {
            self.nodes.get_mut(&next_id).unwrap().prev_id = Some(new_id);
        }

        Ok(new_id)
    }

    #[allow(dead_code)] // exercised only by tests
    pub(super) fn insert_before(&mut self, before_this_id: u32, data: BData) -> Result<u32> {
        if !self.nodes.contains_key(&before_this_id) {
            return Err("Node not found".into());
        }

        let old_prev_id = self.nodes[&before_this_id].prev_id;

        let new_id = self.next_unique_id;
        self.next_unique_id = self.next_unique_id.wrapping_add(1);

        self.nodes.insert(
            new_id,
            BNode::new(new_id, Some(before_this_id), old_prev_id, data),
        );
        self.nodes.get_mut(&before_this_id).unwrap().prev_id = Some(new_id);

        if let Some(prev_id) = old_prev_id {
            self.nodes.get_mut(&prev_id).unwrap().next_id = Some(new_id);
        }

        // In an open boundary, inserting before the head makes the new node the new head
        if !self.is_closed() && before_this_id == self.head_id {
            self.head_id = new_id;
        }

        Ok(new_id)
    }

    pub(super) fn get_node(&self, id: u32) -> Option<&BNode> {
        self.nodes.get(&id)
    }

    #[allow(dead_code)] // exercised only by tests
    pub(super) fn try_remove(&mut self, id: u32) -> Result<()> {
        if !self.nodes.contains_key(&id) {
            return Err("Node not found".into());
        }
        let node = self.nodes.remove(&id).unwrap();

        // Filter out self-references so a single-node closed boundary collapses cleanly
        let eff_prev = node.prev_id.filter(|&p| p != id);
        let eff_next = node.next_id.filter(|&n| n != id);

        if let Some(prev) = eff_prev {
            self.nodes.get_mut(&prev).unwrap().next_id = eff_next;
        }
        if let Some(next) = eff_next {
            self.nodes.get_mut(&next).unwrap().prev_id = eff_prev;
        }

        if id == self.head_id {
            self.head_id = eff_next.unwrap_or(u32::MAX);
        }

        Ok(())
    }

    pub(super) fn tail_id(&self) -> Option<u32> {
        if self.is_empty() {
            return None;
        }
        if self.is_closed() {
            self.nodes[&self.head_id].prev_id
        } else {
            let mut cur = self.head_id;
            loop {
                match self.nodes[&cur].next_id {
                    Some(next) => cur = next,
                    None => return Some(cur),
                }
            }
        }
    }

    #[allow(dead_code)] // exercised only by tests
    pub(super) fn push_data(&mut self, data: BData) -> Result<()> {
        match self.tail_id() {
            None => {
                self.insert_first(data)?;
            }
            Some(tail) => {
                self.insert_after(tail, data)?;
            }
        }
        Ok(())
    }

    /// Returns an iterator which iterates over the data elements of the array in order from the
    /// head to the tail.
    pub(super) fn iter(&self) -> BIter<'_> {
        BIter {
            data: self,
            current: if self.is_empty() {
                None
            } else {
                Some(self.head_id)
            },
            head: self.head_id,
            done: self.is_empty(),
        }
    }

    /// Get the starting point of the element with the given ID. Within the boundary, individual
    /// elements store their endpoint, and start at the endpoint of the previous element. This
    /// method finds the previous element and returns its endpoint, which serves as the starting
    /// point for the specified element.
    ///
    /// This will return an `Err` if the data has no elements yet, or if an invalid node is
    /// provided.
    ///
    /// # Arguments
    ///
    /// * `id`: The ID of the element to find the starting point of
    ///
    /// returns: Result<OPoint<f64, Const<2>>, Box<dyn Error, Global>>
    ///
    /// # Examples
    pub fn start_point_of(&self, id: u32) -> Result<Point2> {
        if self.is_empty() {
            return Err("Boundary has no elements".into());
        };

        if !self.is_closed() && id == self.head_id {
            return Ok(self.start.unwrap());
        }

        let prev_id = self.nodes[&id]
            .prev_id
            .ok_or("Invalid node id: no previous node")?;
        Ok(self.nodes[&prev_id].data.end_point())
    }

    /// Attempts to create a boundary from the current data. Will return an error if something in
    /// the process fails.
    pub fn try_to_boundary(&self) -> Result<CompositeCurve2> {
        let mut elements: Vec<(u32, Box<dyn BoundaryElement2 + Send + Sync>)> = Vec::new();
        for (id, e) in self.iter() {
            let start = self.start_point_of(id)?;
            match e {
                BData::Seg((x, y)) => {
                    let end = Point2::new(*x, *y);
                    let seg = Segment2::new(&start, &end)?;
                    elements.push((id, Box::new(seg)));
                }
                BData::Arc((cx, cy, ex, ey, cw)) => {
                    let end = Point2::new(*ex, *ey);
                    let center = Point2::new(*cx, *cy);
                    let arc = Arc2::from_ends(&start, &end, &center, *cw)?;
                    elements.push((id, Box::new(arc)));
                }
            }
        }
        CompositeCurve2::try_new(elements, self.is_closed())
    }

    fn last_data(&self) -> Option<&BData> {
        self.tail_id().map(|id| &self.nodes[&id].data)
    }
}

// ===============================================================================================
//  Basic editing functionality
// ===============================================================================================
pub trait BoundaryAddData {
    fn add_data(&mut self, data: BData) -> u32;

    fn last_point(&self) -> Option<Point2>;
}

impl BoundaryAddData for BoundaryData2 {
    fn add_data(&mut self, data: BData) -> u32 {
        if self.nodes.is_empty() {
            self.insert_first(data).unwrap()
        } else {
            self.insert_after(self.tail_id().unwrap(), data).unwrap()
        }
    }

    fn last_point(&self) -> Option<Point2> {
        match self.last_data() {
            None => self.start,
            Some(BData::Seg((x, y))) => Some(Point2::new(*x, *y)),
            Some(BData::Arc((_cx, _cy, ex, ey, _))) => Some(Point2::new(*ex, *ey)),
        }
    }
}

impl BoundaryEditor for BoundaryData2 {}

// ===============================================================================================
//  Internal node and iterator structure
// ===============================================================================================

#[derive(Debug, Clone, Serialize, Deserialize)]
pub(super) struct BNode {
    pub(super) id: u32,
    pub(super) next_id: Option<u32>,
    pub(super) prev_id: Option<u32>,
    pub(super) data: BData,
}

impl BNode {
    pub(super) fn new(id: u32, next_id: Option<u32>, prev_id: Option<u32>, data: BData) -> BNode {
        Self {
            id,
            next_id,
            prev_id,
            data,
        }
    }
}

pub(super) struct BIter<'a> {
    data: &'a BoundaryData2,
    current: Option<u32>,
    head: u32,
    done: bool,
}

impl<'a> Iterator for BIter<'a> {
    type Item = (u32, &'a BData);

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let id = self.current?;
        let node = &self.data.nodes[&id];
        let item = (id, &node.data);

        match node.next_id {
            None => self.done = true,
            Some(next) if next == self.head => self.done = true,
            Some(next) => self.current = Some(next),
        }

        Some(item)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seg(x: f64, y: f64) -> BData {
        BData::Seg((x, y))
    }

    /// Walk an open boundary from head to tail, returning node ids in order.
    fn walk_open(bd: &BoundaryData2) -> Vec<u32> {
        if bd.is_empty() {
            return vec![];
        }
        let mut ids = Vec::new();
        let mut cur = bd.head_id;
        loop {
            ids.push(cur);
            match bd.nodes[&cur].next_id {
                Some(next) => cur = next,
                None => break,
            }
        }
        ids
    }

    /// Walk a closed boundary one full revolution from head, returning node ids in order.
    fn walk_closed(bd: &BoundaryData2) -> Vec<u32> {
        if bd.is_empty() {
            return vec![];
        }
        let mut ids = Vec::new();
        let start = bd.head_id;
        let mut cur = start;
        loop {
            ids.push(cur);
            let next = bd.nodes[&cur].next_id.expect("closed node must have next");
            if next == start {
                break;
            }
            cur = next;
        }
        ids
    }

    /// Verify every next/prev back-link is mutually consistent.
    fn check_integrity(bd: &BoundaryData2) {
        for (id, node) in &bd.nodes {
            if let Some(next) = node.next_id {
                assert_eq!(
                    bd.nodes[&next].prev_id,
                    Some(*id),
                    "node {id} -> next {next}, but {next}.prev != {id}"
                );
            }
            if let Some(prev) = node.prev_id {
                assert_eq!(
                    bd.nodes[&prev].next_id,
                    Some(*id),
                    "node {id} -> prev {prev}, but {prev}.next != {id}"
                );
            }
        }
    }

    #[test]
    fn insert_first_open() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let id = bd.insert_first(seg(1.0, 0.0)).unwrap();
        assert_eq!(bd.head_id, id);
        assert_eq!(bd.len(), 1);
        assert_eq!(bd.nodes[&id].next_id, None);
        assert_eq!(bd.nodes[&id].prev_id, None);
    }

    #[test]
    fn insert_first_closed() {
        let mut bd = BoundaryData2::new_closed();
        let id = bd.insert_first(seg(1.0, 0.0)).unwrap();
        assert_eq!(bd.head_id, id);
        assert_eq!(bd.len(), 1);
        // single-node closed boundary is self-referential
        assert_eq!(bd.nodes[&id].next_id, Some(id));
        assert_eq!(bd.nodes[&id].prev_id, Some(id));
    }

    #[test]
    fn insert_first_twice_is_error() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        bd.insert_first(seg(1.0, 0.0)).unwrap();
        assert!(bd.insert_first(seg(2.0, 0.0)).is_err());
    }

    #[test]
    fn insert_after_open_single() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        check_integrity(&bd);
        assert_eq!(walk_open(&bd), vec![a, b]);
        assert_eq!(bd.nodes[&b].next_id, None);
    }

    #[test]
    fn insert_after_open_middle() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let c = bd.insert_after(a, seg(3.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        check_integrity(&bd);
        assert_eq!(walk_open(&bd), vec![a, b, c]);
    }

    #[test]
    fn insert_after_closed_single() {
        let mut bd = BoundaryData2::new_closed();
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        check_integrity(&bd);
        assert_eq!(walk_closed(&bd), vec![a, b]);
    }

    #[test]
    fn insert_after_closed_middle() {
        let mut bd = BoundaryData2::new_closed();
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let c = bd.insert_after(a, seg(3.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        check_integrity(&bd);
        assert_eq!(walk_closed(&bd), vec![a, b, c]);
    }

    #[test]
    fn insert_after_invalid_id_is_error() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        assert!(bd.insert_after(99, seg(1.0, 0.0)).is_err());
    }

    #[test]
    fn insert_before_open_head_updates_head() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let b = bd.insert_first(seg(2.0, 0.0)).unwrap();
        let a = bd.insert_before(b, seg(1.0, 0.0)).unwrap();
        check_integrity(&bd);
        assert_eq!(bd.head_id, a);
        assert_eq!(walk_open(&bd), vec![a, b]);
        assert_eq!(bd.nodes[&a].prev_id, None);
    }

    #[test]
    fn insert_before_open_middle() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let c = bd.insert_after(a, seg(3.0, 0.0)).unwrap();
        let b = bd.insert_before(c, seg(2.0, 0.0)).unwrap();
        check_integrity(&bd);
        assert_eq!(walk_open(&bd), vec![a, b, c]);
    }

    #[test]
    fn insert_before_closed_head_does_not_change_head() {
        let mut bd = BoundaryData2::new_closed();
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let original_head = bd.head_id;
        let z = bd.insert_before(a, seg(0.0, 0.0)).unwrap();
        check_integrity(&bd);
        // head_id must not change for a closed boundary
        assert_eq!(bd.head_id, original_head);
        // z should appear just before a in the walk
        let order = walk_closed(&bd);
        let pos_a = order.iter().position(|&x| x == a).unwrap();
        let pos_z = order.iter().position(|&x| x == z).unwrap();
        assert_eq!((pos_z + 1) % order.len(), pos_a);
    }

    #[test]
    fn insert_before_closed_middle() {
        let mut bd = BoundaryData2::new_closed();
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let c = bd.insert_after(a, seg(3.0, 0.0)).unwrap();
        let b = bd.insert_before(c, seg(2.0, 0.0)).unwrap();
        check_integrity(&bd);
        assert_eq!(walk_closed(&bd), vec![a, b, c]);
    }

    #[test]
    fn insert_before_invalid_id_is_error() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        assert!(bd.insert_before(99, seg(1.0, 0.0)).is_err());
    }

    #[test]
    fn remove_only_node_open() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        bd.try_remove(a).unwrap();
        assert_eq!(bd.len(), 0);
        assert_eq!(bd.head_id, u32::MAX);
    }

    #[test]
    fn remove_only_node_closed() {
        let mut bd = BoundaryData2::new_closed();
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        bd.try_remove(a).unwrap();
        assert_eq!(bd.len(), 0);
        assert_eq!(bd.head_id, u32::MAX);
    }

    #[test]
    fn remove_head_open() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        let c = bd.insert_after(b, seg(3.0, 0.0)).unwrap();
        bd.try_remove(a).unwrap();
        check_integrity(&bd);
        assert_eq!(bd.head_id, b);
        assert_eq!(bd.nodes[&b].prev_id, None);
        assert_eq!(walk_open(&bd), vec![b, c]);
    }

    #[test]
    fn remove_tail_open() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        let c = bd.insert_after(b, seg(3.0, 0.0)).unwrap();
        bd.try_remove(c).unwrap();
        check_integrity(&bd);
        assert_eq!(bd.nodes[&b].next_id, None);
        assert_eq!(walk_open(&bd), vec![a, b]);
    }

    #[test]
    fn remove_middle_open() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        let c = bd.insert_after(b, seg(3.0, 0.0)).unwrap();
        bd.try_remove(b).unwrap();
        check_integrity(&bd);
        assert_eq!(walk_open(&bd), vec![a, c]);
    }

    #[test]
    fn remove_head_closed() {
        let mut bd = BoundaryData2::new_closed();
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        let c = bd.insert_after(b, seg(3.0, 0.0)).unwrap();
        bd.try_remove(a).unwrap();
        check_integrity(&bd);
        assert_eq!(bd.head_id, b);
        assert_eq!(walk_closed(&bd), vec![b, c]);
    }

    #[test]
    fn remove_non_head_closed() {
        let mut bd = BoundaryData2::new_closed();
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        let c = bd.insert_after(b, seg(3.0, 0.0)).unwrap();
        bd.try_remove(b).unwrap();
        check_integrity(&bd);
        assert_eq!(bd.head_id, a);
        assert_eq!(walk_closed(&bd), vec![a, c]);
    }

    #[test]
    fn remove_invalid_id_is_error() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        assert!(bd.try_remove(99).is_err());
    }

    fn arc(cx: f64, cy: f64, ex: f64, ey: f64, cw: bool) -> BData {
        BData::Arc((cx, cy, ex, ey, cw))
    }

    // ===========================================================================================
    // Serialize / Deserialize tests
    // ===========================================================================================

    #[test]
    fn serde_empty_open_boundary() {
        let bd = BoundaryData2::new_open(Point2::new(1.5, 2.5));
        let json = serde_json::to_string(&bd).unwrap();
        let bd2: BoundaryData2 = serde_json::from_str(&json).unwrap();
        assert_eq!(bd2.len(), 0);
        assert!(!bd2.is_closed());
        assert_eq!(bd2.start, Some(Point2::new(1.5, 2.5)));
        assert_eq!(bd2.head_id, u32::MAX);
    }

    #[test]
    fn serde_empty_closed_boundary() {
        let bd = BoundaryData2::new_closed();
        let json = serde_json::to_string(&bd).unwrap();
        let bd2: BoundaryData2 = serde_json::from_str(&json).unwrap();
        assert_eq!(bd2.len(), 0);
        assert!(bd2.is_closed());
        assert_eq!(bd2.start, None);
        assert_eq!(bd2.head_id, u32::MAX);
    }

    #[test]
    fn serde_open_boundary_segments_preserves_walk_order() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();
        let c = bd.insert_after(b, seg(3.0, 0.0)).unwrap();

        let json = serde_json::to_string(&bd).unwrap();
        let bd2: BoundaryData2 = serde_json::from_str(&json).unwrap();

        check_integrity(&bd2);
        assert_eq!(bd2.len(), 3);
        assert!(!bd2.is_closed());
        assert_eq!(bd2.start, Some(Point2::new(0.0, 0.0)));
        assert_eq!(walk_open(&bd2), vec![a, b, c]);
    }

    #[test]
    fn serde_closed_boundary_segments_preserves_walk_order() {
        let mut bd = BoundaryData2::new_closed();
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 1.0)).unwrap();
        let c = bd.insert_after(b, seg(0.0, 1.0)).unwrap();

        let json = serde_json::to_string(&bd).unwrap();
        let bd2: BoundaryData2 = serde_json::from_str(&json).unwrap();

        check_integrity(&bd2);
        assert_eq!(bd2.len(), 3);
        assert!(bd2.is_closed());
        assert_eq!(bd2.head_id, bd.head_id);
        assert_eq!(walk_closed(&bd2), vec![a, b, c]);
    }

    #[test]
    fn serde_open_boundary_with_arcs_preserves_data() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, arc(1.0, 0.5, 1.0, 1.0, false)).unwrap();
        let c = bd.insert_after(b, seg(0.0, 1.0)).unwrap();

        let json = serde_json::to_string(&bd).unwrap();
        let bd2: BoundaryData2 = serde_json::from_str(&json).unwrap();

        check_integrity(&bd2);
        assert_eq!(bd2.len(), 3);
        assert_eq!(walk_open(&bd2), vec![a, b, c]);

        // Verify arc payload survived round-trip
        match &bd2.nodes[&b].data {
            BData::Arc((cx, cy, ex, ey, cw)) => {
                assert_eq!((*cx, *cy, *ex, *ey, *cw), (1.0, 0.5, 1.0, 1.0, false));
            }
            _ => panic!("expected arc at node b"),
        }
    }

    #[test]
    fn serde_preserves_next_unique_id() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        bd.insert_after(a, seg(2.0, 0.0)).unwrap();

        let json = serde_json::to_string(&bd).unwrap();
        let bd2: BoundaryData2 = serde_json::from_str(&json).unwrap();

        assert_eq!(bd2.next_unique_id, bd.next_unique_id);
    }

    #[test]
    fn serde_deserialized_open_boundary_can_still_be_extended() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(2.0, 0.0)).unwrap();

        let json = serde_json::to_string(&bd).unwrap();
        let mut bd2: BoundaryData2 = serde_json::from_str(&json).unwrap();

        // Inserting after deserialization must not collide with existing ids
        let c = bd2.insert_after(b, seg(3.0, 0.0)).unwrap();
        check_integrity(&bd2);
        assert_eq!(bd2.len(), 3);
        assert_eq!(walk_open(&bd2), vec![a, b, c]);
    }

    #[test]
    fn serde_deserialized_boundary_builds_same_boundary2() {
        let mut bd = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let a = bd.insert_first(seg(1.0, 0.0)).unwrap();
        let b = bd.insert_after(a, seg(1.0, 1.0)).unwrap();
        bd.insert_after(b, seg(0.0, 1.0)).unwrap();

        let original = bd.try_to_boundary().unwrap();

        let json = serde_json::to_string(&bd).unwrap();
        let bd2: BoundaryData2 = serde_json::from_str(&json).unwrap();
        let restored = bd2.try_to_boundary().unwrap();

        assert_eq!(original.len(), restored.len());
    }
}
