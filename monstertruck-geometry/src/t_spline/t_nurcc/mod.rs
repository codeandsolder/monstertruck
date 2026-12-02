use super::{ControlPoint, Result, Tmesh};
use crate::errors::Error;

mod chart;
mod refinement;
mod topology;

/// One quadrilateral T-NURCC face specification: each corner index is paired
/// with the directed knot-interval chain leading to the next corner.
pub type TnurccFaceSpec = [(usize, Vec<(usize, f64)>); 4];

/// A closed T-NURCC control mesh with indexed topology.
///
/// See Sederberg et al. (1998, 2003). The topology is immutable between
/// refinement steps; points and incidences are owned directly.
#[derive(Clone, Debug)]
pub struct Tnurcc<P> {
    points: Vec<P>,
    topology: topology::Topology,
}

impl<P> Tnurcc<P> {
    /// Construct a closed, consistently oriented T-NURCC control mesh.
    ///
    /// Each face specifies four corners in boundary order. The chain after
    /// a corner lists the subsequent vertex indices and the interval from
    /// the preceding vertex, ending at the next corner. Intermediate
    /// vertices on a side are supported; opposing sides must have equal
    /// total knot intervals. Zero intervals are allowed for crease stencils.
    /// All vertices must belong to a closed manifold fan.
    ///
    /// # Errors
    /// Returns an error for invalid indices or intervals, incomplete or
    /// nonrectangular faces, inconsistent shared edges, or nonmanifold topology.
    pub fn new(points: Vec<P>, faces: Vec<TnurccFaceSpec>) -> Result<Self> {
        let topology = topology::Topology::new(points.len(), faces)?;
        Ok(Self { points, topology })
    }

    /// Creates a new `Tnurcc` from a quad mesh. All knot intervals are set to 1.0.
    /// The mesh must be closed (every edge shared by exactly 2 faces).
    /// Face winding order should be consistent (counter-clockwise recommended).
    ///
    /// # Errors
    /// - Any error from [`Tnurcc::new`] if the mesh is malformed.
    /// - `Ok(Tnurcc)` on success.
    pub fn from_quad_mesh(positions: Vec<P>, quad_faces: &[[usize; 4]]) -> Result<Self> {
        let faces = quad_faces
            .iter()
            .map(|face| {
                [
                    (face[0], vec![(face[1], 1.0)]),
                    (face[1], vec![(face[2], 1.0)]),
                    (face[2], vec![(face[3], 1.0)]),
                    (face[3], vec![(face[0], 1.0)]),
                ]
            })
            .collect();
        Self::new(positions, faces)
    }
}

impl<P: ControlPoint<f64>> Tnurcc<P> {
    /// Apply one nonuniform Catmull-Clark refinement step.
    ///
    /// The new points and complete topology are computed from the original
    /// mesh before replacing it, so a failed refinement leaves it unchanged.
    ///
    /// # Errors
    /// Returns an error if the refinement produces invalid geometry or topology.
    pub fn global_subdivide(&mut self) -> Result<()> {
        let (points, topology) = refinement::subdivide(&self.points, &self.topology)?;
        self.points = points;
        self.topology = topology;
        Ok(())
    }

    /// Refine and unfold a parametric patch from the first face.
    ///
    /// The patch grows from the first face along complete rectangular strips
    /// with compatible knot intervals. Incompatible frontiers terminate the
    /// patch. Seam vertices may be copied, but source faces never overlap in
    /// the chart. A single rectangular chart need not cover a closed surface.
    ///
    /// # Errors
    /// Returns an error if refinement fails, or the component cannot be
    /// started as a finite rectangular chart.
    pub fn to_tmesh(&self, subdivision_levels: usize) -> Result<Tmesh<P>> {
        if subdivision_levels == 0 {
            return chart::extract(&self.points, &self.topology);
        }
        let mut refined = self.clone();
        for _ in 0..subdivision_levels {
            refined.global_subdivide()?;
        }
        chart::extract(&refined.points, &refined.topology)
    }
}

#[cfg(test)]
mod tests;
