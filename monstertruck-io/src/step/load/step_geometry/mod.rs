use crate::step::save;
use derive_more::From;
use monstertruck_derive::{StepCurve, StepFormat, StepLength, StepSurface};
use serde::{Deserialize, Serialize};

/// re-export structs in `monstertruck-geometry` and `monstertruck-mesh`.
pub mod re_exports {
    pub use monstertruck_geometry::prelude::*;
    pub use monstertruck_mesh::*;
}
pub use re_exports::*;

/// Errors that occur when converting STEP format
pub type StepConvertingError = Box<dyn std::error::Error + Send + Sync + 'static>;

/// `ellipse`, realized in `monstertruck`
pub type Ellipse<P, M> = Processor<TrimmedCurve<UnitCircle<P>>, M>;
/// `hyperbola`, realized in `monstertruck`
pub type Hyperbola<P, M> = Processor<TrimmedCurve<UnitHyperbola<P>>, M>;
/// `parabola`, realized in `monstertruck`
pub type Parabola<P, M> = Processor<TrimmedCurve<UnitParabola<P>>, M>;
/// `spherical_surface`, realized in `monstertruck`
pub type SphericalSurface = Processor<Sphere, Matrix4>;
/// `cylindrical_surface`, realized in `monstertruck`
pub type CylindricalSurface = Processor<RevolutionSurface<Line<Point3>>, Matrix4>;
/// `toroidal_surface`, realized in `monstertruck`
pub type ToroidalSurface = Processor<Torus, Matrix4>;
/// `conical_surface`, realized in `monstertruck`
pub type ConicalSurface = Processor<RevolutionSurface<Line<Point3>>, Matrix4>;
/// `surface_of_linear_extrusion`, realized in `monstertruck`
pub type StepExtrusionSurface = ExtrusionSurface<Curve3D, Vector3>;
/// `surface_of_revolution`, realized in `monstertruck`
pub type StepRevolutionSurface = Processor<RevolutionSurface<Curve3D>, Matrix4>;
/// STEP parameter curve on a surface, realized in `monstertruck`.
pub type StepParameterCurve =
    monstertruck_geometry::prelude::ParameterCurve<Box<Curve2D>, Box<Surface>>;

/// STEP `surface_curve` trim lookup on a specific surface.
#[derive(Clone, Copy, Debug)]
pub struct SurfaceCurveTrimRef<'a> {
    curve: &'a SurfaceCurve3D,
    surface: &'a Surface,
}

impl<'a> SurfaceCurveTrimRef<'a> {
    /// Creates a new trim lookup reference.
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub const fn new(curve: &'a SurfaceCurve3D, surface: &'a Surface) -> Self {
        Self { curve, surface }
    }

    /// Returns the referenced STEP `surface_curve`.
    #[must_use = "Ignoring this result discards the referenced STEP `surface_curve`."]
    pub const fn curve(self) -> &'a SurfaceCurve3D { self.curve }

    /// Returns the target surface.
    #[must_use = "Ignoring this result discards the target surface."]
    pub const fn surface(self) -> &'a Surface { self.surface }
}

/// STEP curve trim lookup on a specific surface.
#[derive(Clone, Copy, Debug)]
pub struct CurveTrimRef<'a> {
    curve: &'a Curve3D,
    surface: &'a Surface,
}

impl<'a> CurveTrimRef<'a> {
    /// Creates a new trim lookup reference.
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub const fn new(curve: &'a Curve3D, surface: &'a Surface) -> Self { Self { curve, surface } }

    /// Returns the referenced curve.
    #[must_use = "Ignoring this result discards the referenced curve."]
    pub const fn curve(self) -> &'a Curve3D { self.curve }

    /// Returns the target surface.
    #[must_use = "Ignoring this result discards the target surface."]
    pub const fn surface(self) -> &'a Surface { self.surface }
}

/// Preferred master representation for a STEP `surface_curve`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum SurfaceCurveRepresentation {
    Curve3D,
    ParameterCurve0,
    ParameterCurve1,
}

/// STEP `surface_curve` flavor.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum SurfaceCurveKind {
    Surface,
    Seam,
    Intersection,
}

/// Associated geometry entry of a STEP `surface_curve`.
#[derive(Clone, Debug, PartialEq, From, Serialize, Deserialize)]
pub enum SurfaceCurveAssociatedGeometry {
    ParameterCurve(StepParameterCurve),
    Surface(Box<Surface>),
}

/// STEP `surface_curve` with preserved associated trim geometry.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SurfaceCurve3D {
    kind: SurfaceCurveKind,
    leader: Box<Curve3D>,
    associated_geometry: Vec<SurfaceCurveAssociatedGeometry>,
    master_representation: SurfaceCurveRepresentation,
}

impl SurfaceCurve3D {
    // Numeric defense in depth for source/transported pcurves. Exact callers
    // must establish carrier/chart identity independently; these samples are
    // not allowed to promote a heuristic candidate into exact geometry.
    fn parameter_curve_sanity_matches_leader_on_surface(
        &self,
        curve: &StepParameterCurve,
        surface: &Surface,
    ) -> bool {
        let (curve_min, curve_max) = curve.curve().range_tuple();
        let (leader_min, leader_max) = self.leader().range_tuple();
        let tolerance2 = (DEFAULT_NUMERICAL_TOLERANCES.recovery_geometry_factor * KERNEL_EPSILON)
            .powi(2)
            .max(KERNEL_EPSILON_SQUARED);
        [0.0, 0.5, 1.0].into_iter().all(|fraction| {
            let curve_t = f64::mul_add(curve_max - curve_min, fraction, curve_min);
            let leader_t = f64::mul_add(leader_max - leader_min, fraction, leader_min);
            let uv = curve.curve().evaluate(curve_t);
            let surface_point = surface.evaluate(uv.x, uv.y);
            let leader_point = self.leader().evaluate(leader_t);
            surface_point.distance2(leader_point) <= tolerance2
        })
    }

    pub(crate) fn same_surface(lhs: &Surface, rhs: &Surface) -> bool {
        if lhs == rhs {
            true
        } else if let (Some((lu0, lu1)), Some((lv0, lv1)), Some((ru0, ru1)), Some((rv0, rv1))) = (
            lhs.try_range_tuple().0,
            lhs.try_range_tuple().1,
            rhs.try_range_tuple().0,
            rhs.try_range_tuple().1,
        ) {
            [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0), (0.5, 0.5)]
                .into_iter()
                .all(|(s, t)| {
                    let lp = lhs.evaluate(
                        f64::mul_add(lu1 - lu0, s, lu0),
                        f64::mul_add(lv1 - lv0, t, lv0),
                    );
                    let rp = rhs.evaluate(
                        f64::mul_add(ru1 - ru0, s, ru0),
                        f64::mul_add(rv1 - rv0, t, rv0),
                    );
                    lp.near(&rp)
                })
        } else {
            false
        }
    }

    /// Creates a new STEP `surface_curve`.
    #[must_use = "The newly constructed value is returned rather than retained by this constructor."]
    pub const fn new(
        kind: SurfaceCurveKind,
        leader: Box<Curve3D>,
        associated_geometry: Vec<SurfaceCurveAssociatedGeometry>,
        master_representation: SurfaceCurveRepresentation,
    ) -> Self {
        Self {
            kind,
            leader,
            associated_geometry,
            master_representation,
        }
    }

    /// Returns the STEP `surface_curve` flavor.
    #[must_use = "Ignoring this result discards the STEP `surface_curve` flavor."]
    pub const fn kind(&self) -> SurfaceCurveKind { self.kind }

    /// Returns the master representation.
    #[must_use = "Ignoring this result discards the master representation."]
    pub const fn master_representation(&self) -> SurfaceCurveRepresentation {
        self.master_representation
    }

    /// Returns the 3D leader curve.
    #[must_use = "Ignoring this result discards the 3D leader curve."]
    pub fn leader(&self) -> &Curve3D { self.leader.as_ref() }

    /// Returns the mutable 3D leader curve.
    pub fn leader_mut(&mut self) -> &mut Curve3D { self.leader.as_mut() }

    /// Returns the associated geometries.
    #[must_use = "Ignoring this result discards the associated geometries."]
    pub fn associated_geometry(&self) -> &[SurfaceCurveAssociatedGeometry] {
        &self.associated_geometry
    }

    /// Returns the first associated `ParameterCurve` whose basis surface matches `surface`.
    #[must_use = "Ignoring this result discards the first associated `ParameterCurve` whose basis surface matches `surface`."]
    pub fn parameter_curve_on(&self, surface: &Surface) -> Option<&StepParameterCurve> {
        self.associated_geometry
            .iter()
            .filter_map(|entry| match entry {
                SurfaceCurveAssociatedGeometry::ParameterCurve(curve) => Some(curve),
                SurfaceCurveAssociatedGeometry::Surface(_) => None,
            })
            .find(|curve| {
                (curve.surface().as_ref() == surface
                    || Self::same_surface(curve.surface().as_ref(), surface))
                    && self.parameter_curve_sanity_matches_leader_on_surface(curve, surface)
            })
    }

    /// Bind an authored pcurve to the actual edge interval. STEP LINEs are
    /// infinite carriers; their converted unit segment is not the edge trim.
    /// Recover the exact finite trim from the spatial leader and retain the
    /// authored periodic branch when the reconstructed curve lies on that line.
    pub(crate) fn bounded_parameter_curve_on(
        &self,
        authored: &StepParameterCurve,
        surface: &Surface,
    ) -> Option<StepParameterCurve> {
        let source = authored.surface().as_ref();
        let candidate = if source == surface {
            authored.clone()
        } else {
            let map = same_domain::affine_same_domain_parameter_map(source, surface)?;
            StepParameterCurve::new(authored.curve().transformed(map), Box::new(surface.clone()))
        };
        if self.parameter_curve_sanity_matches_leader_on_surface(&candidate, surface) {
            return Some(candidate);
        }
        let Curve2D::Line(line) = candidate.curve().as_ref() else {
            return None;
        };
        let direction = line.1 - line.0;
        let length2 = direction.norm_squared();
        if !length2.is_finite() || length2 <= 0.0 {
            return None;
        }
        let trim = StepParameterCurve::try_from(CurveTrimRef::new(self.leader(), surface)).ok()?;
        // Only a structurally linear reconstructed UV curve can be certified
        // to lie on the authored line by testing its defining points.
        let points = match trim.curve().as_ref() {
            Curve2D::Line(line) => vec![line.0, line.1],
            Curve2D::BsplineCurve(spline) if spline.degree() == 1 => {
                spline.control_points().clone()
            }
            _ => return None,
        };
        let anchor = *points.first()?;
        let closest = line.0 + direction * ((anchor - line.0).dot(&direction) / length2);
        let mut shift = Vector2::new(0.0, 0.0);
        for (axis, period) in [surface.period_u(), surface.period_v()]
            .into_iter()
            .enumerate()
        {
            if let Some(period) = period {
                shift[axis] = ((closest[axis] - anchor[axis]) / period).round() * period;
            }
        }
        let on_line = |point: Point2| {
            let offset = point + shift - line.0;
            let residual = offset - direction * (offset.dot(&direction) / length2);
            residual.norm() <= KERNEL_EPSILON
        };
        if !points.into_iter().all(on_line) {
            return None;
        }
        let map = Matrix3::from_columns(&[
            Vector3::x(),
            Vector3::y(),
            Vector3::new(shift.x, shift.y, 1.0),
        ]);
        let bounded =
            StepParameterCurve::new(trim.curve().transformed(map), Box::new(surface.clone()));
        self.parameter_curve_sanity_matches_leader_on_surface(&bounded, surface)
            .then_some(bounded)
    }

    /// Returns an associated parameter curve expressed in `surface`'s chart.
    ///
    /// Existing STEP pcurves are preferred over reconstructing trims from 3-D
    /// geometry. When the stored basis surface is the same support but uses a
    /// different affine chart (plane/cylinder/cone/torus), transport the entire
    /// 2-D curve through the proven chart map and then verify it against the 3-D
    /// leader on the target surface. Spherical chart changes are intentionally
    /// excluded because a changed polar axis is generally nonlinear in UV.
    pub(crate) fn parameter_curve_reparameterized_on(
        &self,
        surface: &Surface,
    ) -> Option<StepParameterCurve> {
        self.associated_geometry.iter().find_map(|entry| {
            let SurfaceCurveAssociatedGeometry::ParameterCurve(curve) = entry else {
                return None;
            };
            self.bounded_parameter_curve_on(curve, surface)
        })
    }
}

/// `conic` in 2D, realized in `monstertruck`
#[derive(
    Clone,
    Copy,
    Debug,
    PartialEq,
    From,
    Serialize,
    Deserialize,
    ParametricCurve,
    BoundedCurve,
    Cut,
    Invertible,
    ParameterDivision1D,
    SearchParameterD1,
    SearchNearestParameterD1,
    TransformedM3,
    SelfSameGeometry,
    StepLength,
    StepFormat,
    StepCurve,
)]
pub enum Conic2D {
    Ellipse(Ellipse<Point2, Matrix3>),
    Hyperbola(Hyperbola<Point2, Matrix3>),
    Parabola(Parabola<Point2, Matrix3>),
}

/// `curve` in 2D, realized in `monstertruck`
#[derive(
    Clone,
    Debug,
    PartialEq,
    From,
    Serialize,
    Deserialize,
    ParametricCurve,
    BoundedCurve,
    Cut,
    Invertible,
    ParameterDivision1D,
    SearchParameterD1,
    SearchNearestParameterD1,
    TransformedM3,
    SelfSameGeometry,
    StepLength,
    StepFormat,
    StepCurve,
)]

pub enum Curve2D {
    Line(Line<Point2>),
    Polyline(PolylineCurve<Point2>),
    Conic(Conic2D),
    BsplineCurve(BsplineCurve<Point2>),
    NurbsCurve(NurbsCurve<Vector3>),
}

/// `conic` in 3D, realized in `monstertruck`
#[derive(
    Clone,
    Copy,
    Debug,
    PartialEq,
    From,
    Serialize,
    Deserialize,
    ParametricCurve,
    BoundedCurve,
    Cut,
    Invertible,
    ParameterDivision1D,
    SearchParameterD1,
    SearchNearestParameterD1,
    TransformedM4,
    SelfSameGeometry,
    StepLength,
    StepFormat,
    StepCurve,
)]
pub enum Conic3D {
    Ellipse(Ellipse<Point3, Matrix4>),
    Hyperbola(Hyperbola<Point3, Matrix4>),
    Parabola(Parabola<Point3, Matrix4>),
}

/// `curve` in 3D, realized in `monstertruck`
#[derive(
    Clone,
    Debug,
    PartialEq,
    From,
    Serialize,
    Deserialize,
    ParametricCurve,
    BoundedCurve,
    Cut,
    Invertible,
    SearchParameterD1,
    SearchNearestParameterD1,
    TransformedM4,
    SelfSameGeometry,
    StepLength,
    StepFormat,
    StepCurve,
)]
pub enum Curve3D {
    Line(Line<Point3>),
    Polyline(PolylineCurve<Point3>),
    Conic(Conic3D),
    BsplineCurve(BsplineCurve<Point3>),
    ParameterCurve(StepParameterCurve),
    SurfaceCurve(SurfaceCurve3D),
    IntersectionCurve(IntersectionCurve<Box<Self>, Box<Surface>, Box<Surface>>),
    NurbsCurve(NurbsCurve<Vector4>),
}

/// `elementary_surface`, realized in `monstertruck`
#[derive(
    Clone,
    Copy,
    Debug,
    PartialEq,
    Serialize,
    Deserialize,
    ParametricSurface3D,
    ParameterDivision2D,
    SearchParameterD2,
    SearchNearestParameterD2,
    Invertible,
    TransformedM4,
    SelfSameGeometry,
)]
pub enum ElementarySurface {
    Plane(Plane),
    Sphere(SphericalSurface),
    CylindricalSurface(CylindricalSurface),
    ToroidalSurface(ToroidalSurface),
    ConicalSurface(ConicalSurface),
}

/// `swept_surface`, realized in `monstertruck`
#[derive(
    Clone,
    Debug,
    From,
    PartialEq,
    Serialize,
    Deserialize,
    ParametricSurface3D,
    ParameterDivision2D,
    SearchParameterD2,
    SearchNearestParameterD2,
    Invertible,
    TransformedM4,
    SelfSameGeometry,
    StepLength,
    StepFormat,
    StepSurface,
)]
pub enum SweepSurface {
    ExtrusionSurface(StepExtrusionSurface),
    RevolutionSurface(StepRevolutionSurface),
}

/// `surface`, realized in `monstertruck`
#[derive(
    Clone,
    Debug,
    From,
    PartialEq,
    Serialize,
    Deserialize,
    ParametricSurface3D,
    ParameterDivision2D,
    SearchParameterD2,
    SearchNearestParameterD2,
    Invertible,
    TransformedM4,
    SelfSameGeometry,
    StepLength,
    StepSurface,
)]
#[surface_intrinsic_bounds(uv_clamp::reported_range_bounds_the_surface)]
pub enum Surface {
    Elementary(ElementarySurface),
    Sweep(SweepSurface),
    Bspline(BsplineSurface<Point3>),
    Nurbs(NurbsSurface<Vector4>),
}

impl save::StepFormat for Surface {
    fn fmt(&self, idx: usize, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        use Surface::{Bspline, Elementary, Nurbs, Sweep};
        match self {
            Elementary(x) => x.fmt(idx, f),
            Sweep(x) => x.fmt(idx, f),
            Bspline(x) => x.fmt(idx, f),
            Nurbs(x) => x.fmt(idx, f),
        }
    }
    fn parameter_space_transform(&self) -> Option<Matrix3> {
        match self {
            Self::Elementary(surface) => surface.parameter_space_transform(),
            _ => None,
        }
    }
}

/// `spherical_surface`, realized in `monstertruck`
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize, StepSurface)]
pub struct Sphere(pub monstertruck_geometry::prelude::Sphere);

impl save::StepSurface for Processor<Sphere, Matrix4> {
    fn same_sense(&self) -> bool { self.orientation() }
}

mod sphere;

#[cfg(test)]
mod tests;

/// Implementation required to apply a closed surface division to a shape parsed from a STEP file.
mod from_pcurve {
    use super::{Curve2D, Curve3D, Surface};
    use monstertruck_geometry::prelude::*;

    impl From<ParameterCurve<Line<Point2>, Surface>> for Curve3D {
        fn from(value: ParameterCurve<Line<Point2>, Surface>) -> Self {
            let (line, surface) = value.decompose();
            Self::ParameterCurve(ParameterCurve::new(
                Curve2D::Line(line).into(),
                surface.into(),
            ))
        }
    }
}

/// Exact oriented analytic carrier recognition.
mod analytic_carrier;
pub use analytic_carrier::analytic_surface_carrier;

/// Analytic support equivalence for safe same-domain face normalization.
mod same_domain;
pub use same_domain::{analytic_carrier, same_surface_domain};

/// implementation for trait `monstertruck_modeling::builder`.
mod geom_impls;
pub use geom_impls::ROUTE_ANALYTIC_SPHERE;
/// implementation for output STEP format.
mod stepout_impls;
/// Provenance of a surface's reported parameter range, and the
/// `MT_STEP_DEBUG_UV_CLAMP` lens over `normalize_uv`'s two writing arms.
mod uv_clamp;
/// Spec 012 U2 measurement harness for [`uv_clamp`]. Test-only.
#[cfg(test)]
mod uv_clamp_probe;
