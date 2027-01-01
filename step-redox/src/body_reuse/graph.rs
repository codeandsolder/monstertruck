use super::BodyReuse;
use crate::cad_ir::RigidTransform;
use std::collections::{HashMap, HashSet, hash_map::DefaultHasher};
use std::hash::{Hash, Hasher};
use step_p21::ast::{EntityInstance, Name, Parameter, Record};
use step_p21::graph::indexed_entity;

// The quantized digest finds candidates only. A separate raw-number check and
// complete bijection below establish reuse, not equality of hash buckets.
const GRID: f64 = 1.0e8;
const RESIDUAL: f64 = 1.0e-9;

#[derive(Debug)]
enum Atom {
    Literal(String),
    Real(f64),
    Ref(u64),
    List(Vec<Self>),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
enum Domain {
    World,
    Uv,
    UvRepresentation,
    UvContext,
}

#[derive(Debug)]
struct Node {
    domain: Domain,
    atoms: Vec<Atom>,
    digest: u64,
    authored_xyz: Option<[f64; 3]>,
}

pub(super) struct Graph {
    root: u64,
    center: [f64; 3],
    quarter: u8,
    nodes: HashMap<u64, Node>,
}

fn rotate(v: [f64; 3], q: u8) -> [f64; 3] {
    let (x, y) = crate::math2::rotate_quarter_xy(v[0], v[1], q);
    [x, y, v[2]]
}

struct Builder<'a> {
    entities: &'a [EntityInstance],
    index: &'a HashMap<u64, usize>,
    center: [f64; 3],
    quarter: u8,
    scale: f64,
    nodes: HashMap<u64, Node>,
    visiting: HashSet<u64>,
}

fn supported_record(name: &str, domain: Domain) -> bool {
    // Distinguish world curves from authored two-dimensional trim charts.
    // A 2D point is supported only through a validated PCURVE representation.
    let allowed_in_domain = match domain {
        Domain::World => !matches!(
            name,
            "DEFINITIONAL_REPRESENTATION"
                | "GEOMETRIC_REPRESENTATION_CONTEXT"
                | "PARAMETRIC_REPRESENTATION_CONTEXT"
                | "REPRESENTATION_CONTEXT"
                | "AXIS2_PLACEMENT_2D"
        ),
        Domain::Uv => matches!(
            name,
            "CARTESIAN_POINT"
                | "DIRECTION"
                | "VECTOR"
                | "LINE"
                | "CIRCLE"
                | "ELLIPSE"
                | "AXIS2_PLACEMENT_2D"
                | "B_SPLINE_CURVE_WITH_KNOTS"
                | "B_SPLINE_CURVE"
                | "BOUNDED_CURVE"
                | "CURVE"
                | "GEOMETRIC_REPRESENTATION_ITEM"
                | "REPRESENTATION_ITEM"
                | "RATIONAL_B_SPLINE_CURVE"
        ),
        Domain::UvRepresentation => name == "DEFINITIONAL_REPRESENTATION",
        Domain::UvContext => matches!(
            name,
            "GEOMETRIC_REPRESENTATION_CONTEXT"
                | "PARAMETRIC_REPRESENTATION_CONTEXT"
                | "REPRESENTATION_CONTEXT"
        ),
    };
    // Only explicit geometric definitions with known placement semantics.
    // Unknown, void-bearing and unsupported parameter-space bodies fall back.
    allowed_in_domain
        && matches!(
            name,
            "MANIFOLD_SOLID_BREP"
                | "CLOSED_SHELL"
                | "ADVANCED_FACE"
                | "FACE_OUTER_BOUND"
                | "FACE_BOUND"
                | "EDGE_LOOP"
                | "ORIENTED_EDGE"
                | "EDGE_CURVE"
                | "VERTEX_POINT"
                | "CARTESIAN_POINT"
                | "DIRECTION"
                | "LINE"
                | "VECTOR"
                | "PLANE"
                | "AXIS2_PLACEMENT_3D"
                | "CIRCLE"
                | "CYLINDRICAL_SURFACE"
                | "CONICAL_SURFACE"
                | "SPHERICAL_SURFACE"
                | "TOROIDAL_SURFACE"
                | "ELLIPSE"
                | "B_SPLINE_CURVE_WITH_KNOTS"
                | "B_SPLINE_CURVE"
                | "BOUNDED_CURVE"
                | "CURVE"
                | "GEOMETRIC_REPRESENTATION_ITEM"
                | "REPRESENTATION_ITEM"
                | "RATIONAL_B_SPLINE_CURVE"
                | "B_SPLINE_SURFACE"
                | "B_SPLINE_SURFACE_WITH_KNOTS"
                | "RATIONAL_B_SPLINE_SURFACE"
                | "BOUNDED_SURFACE"
                | "SURFACE"
                | "SURFACE_CURVE"
                | "SEAM_CURVE"
                | "PCURVE"
                | "DEFINITIONAL_REPRESENTATION"
                | "GEOMETRIC_REPRESENTATION_CONTEXT"
                | "PARAMETRIC_REPRESENTATION_CONTEXT"
                | "REPRESENTATION_CONTEXT"
                | "AXIS2_PLACEMENT_2D"
        )
}

fn explicit_parameter_layout(name: &str, parameters: &[Parameter]) -> bool {
    // Missing placement axes imply world axes rather than rotated axes.
    let entity_ref = |p: &Parameter| matches!(p, Parameter::Ref(Name::Entity(_)));
    match name {
        "AXIS2_PLACEMENT_3D" => parameters.len() == 4 && parameters[2..].iter().all(entity_ref),
        "AXIS2_PLACEMENT_2D" => parameters.len() == 3 && entity_ref(&parameters[2]),
        "PCURVE" => {
            parameters.len() == 3 && entity_ref(&parameters[1]) && entity_ref(&parameters[2])
        }
        "DEFINITIONAL_REPRESENTATION" => {
            parameters.len() == 3
                && matches!(&parameters[1], Parameter::List(items) if !items.is_empty() && items.iter().all(entity_ref))
                && entity_ref(&parameters[2])
        }
        _ => true,
    }
}

fn explicit_uv_context(entity: &EntityInstance) -> bool {
    let EntityInstance::Complex { subsuper, .. } = entity else {
        return false;
    };
    if subsuper.0.len() != 3 {
        return false;
    }
    let geometry = subsuper.0.iter().any(|r| r.name == "GEOMETRIC_REPRESENTATION_CONTEXT"
        && matches!(&r.parameter, Parameter::List(v) if matches!(v.as_slice(), [Parameter::Integer(2)])));
    let parametric = subsuper.0.iter().any(|r| {
        r.name == "PARAMETRIC_REPRESENTATION_CONTEXT"
            && matches!(&r.parameter, Parameter::List(v) if v.is_empty())
    });
    let representation = subsuper.0.iter().any(|r| r.name == "REPRESENTATION_CONTEXT"
        && matches!(&r.parameter, Parameter::List(v) if matches!(v.as_slice(), [Parameter::String(_), Parameter::String(_)])));
    geometry && parametric && representation
}

impl Builder<'_> {
    fn parameter(&mut self, parameter: &Parameter, domain: Domain) -> Option<Atom> {
        Some(match parameter {
            Parameter::Ref(Name::Entity(id)) => {
                self.node(*id, domain)?;
                Atom::Ref(*id)
            }
            // A physical placement does not change parameter-space numbers.
            Parameter::Real(value) if value.is_finite() && domain != Domain::World => {
                Atom::Literal(format!("uv:{:016x}", value.to_bits()))
            }
            Parameter::Real(value) if value.is_finite() => Atom::Real(*value),
            Parameter::Ref(_) | Parameter::Real(_) => return None,
            Parameter::List(values) => Atom::List(
                values
                    .iter()
                    .map(|value| self.parameter(value, domain))
                    .collect::<Option<_>>()?,
            ),
            Parameter::Typed { keyword, parameter } => Atom::List(vec![
                Atom::Literal(format!("typed:{keyword}")),
                self.parameter(parameter, domain)?,
            ]),
            literal => Atom::Literal(format!("{literal:?}")),
        })
    }

    fn record(&mut self, record: &Record, id: u64, domain: Domain) -> Option<Atom> {
        let name = record.name.as_str();
        if !supported_record(name, domain) {
            return None;
        }
        if matches!(name, "CARTESIAN_POINT" | "DIRECTION") && domain == Domain::Uv {
            let Parameter::List(parameters) = &record.parameter else {
                return None;
            };
            let [Parameter::String(_), Parameter::List(coords)] = parameters.as_slice() else {
                return None;
            };
            if coords.len() != 2
                || !coords
                    .iter()
                    .all(|v| crate::step_entities::number(v).is_some_and(f64::is_finite))
            {
                return None;
            }
            return Some(Atom::List(vec![
                Atom::Literal(name.into()),
                self.parameter(&parameters[1], domain)?,
            ]));
        }
        if matches!(name, "CARTESIAN_POINT" | "DIRECTION") {
            let is_point = name == "CARTESIAN_POINT";
            let mut xyz = if is_point {
                crate::step_entities::cartesian_point(id, self.entities, self.index)?
            } else {
                crate::step_entities::direction_components(id, self.entities, self.index)?
            };
            if is_point {
                xyz = std::array::from_fn(|i| (xyz[i] - self.center[i]) * self.scale);
            }
            return Some(Atom::List(vec![
                Atom::Literal(name.into()),
                Atom::List(
                    rotate(xyz, self.quarter)
                        .into_iter()
                        .map(Atom::Real)
                        .collect(),
                ),
            ]));
        }
        let Parameter::List(parameters) = &record.parameter else {
            return None;
        };
        if !explicit_parameter_layout(name, parameters) {
            return None;
        }
        let mut atoms = parameters
            .iter()
            .enumerate()
            .map(|(i, parameter)| {
                if i == 0
                    && domain != Domain::UvContext
                    && matches!(parameter, Parameter::String(_))
                {
                    Some(Atom::Literal("label".into()))
                } else {
                    let child_domain = match (name, i) {
                        ("PCURVE", 2) => Domain::UvRepresentation,
                        ("DEFINITIONAL_REPRESENTATION", 1) => Domain::Uv,
                        ("DEFINITIONAL_REPRESENTATION", 2) => Domain::UvContext,
                        _ => domain,
                    };
                    self.parameter(parameter, child_domain)
                }
            })
            .collect::<Option<Vec<_>>>()?;
        self.normalize_members(name, &mut atoms)?;
        Some(Atom::List(vec![
            Atom::Literal(name.into()),
            Atom::List(atoms),
        ]))
    }

    fn normalize_members(&self, name: &str, atoms: &mut [Atom]) -> Option<()> {
        // Face/shell member order is a set. Wire order may be cyclically shifted
        // but never reversed. Reject indistinguishable members rather than
        // invent a provenance correspondence.
        if matches!(name, "CLOSED_SHELL" | "ADVANCED_FACE" | "EDGE_LOOP") {
            let Atom::List(items) = atoms.get_mut(1)? else {
                return None;
            };
            let keys = items
                .iter()
                .map(|a| {
                    let Atom::Ref(id) = a else { return None };
                    Some(self.nodes.get(id)?.digest)
                })
                .collect::<Option<Vec<_>>>()?;
            if keys.iter().copied().collect::<HashSet<_>>().len() != keys.len() {
                return None;
            }
            if name == "EDGE_LOOP" {
                let (start, _) = keys.iter().enumerate().min_by_key(|(_, key)| **key)?;
                items.rotate_left(start);
            } else {
                items.sort_by_key(|a| {
                    if let Atom::Ref(id) = a {
                        self.nodes.get(id).map(|node| node.digest)
                    } else {
                        None
                    }
                });
            }
        }
        Some(())
    }

    fn node(&mut self, id: u64, domain: Domain) -> Option<()> {
        if let Some(node) = self.nodes.get(&id) {
            return (node.domain == domain).then_some(());
        }
        if self.visiting.len() >= 64 || !self.visiting.insert(id) {
            return None;
        }
        let entity = indexed_entity(id, self.entities, self.index)?;
        let authored_xyz = match entity {
            EntityInstance::Simple { record, .. } if domain == Domain::World => {
                match record.name.as_str() {
                    "CARTESIAN_POINT" => {
                        crate::step_entities::cartesian_point(id, self.entities, self.index)
                    }
                    "DIRECTION" => {
                        crate::step_entities::direction_components(id, self.entities, self.index)
                    }
                    _ => None,
                }
            }
            _ => None,
        };
        // Accept only explicit, dimension-two parametric context semantics.
        if domain == Domain::UvContext && !explicit_uv_context(entity) {
            return None;
        }
        let atoms = match entity {
            EntityInstance::Simple { record, .. } => vec![self.record(record, id, domain)?],
            EntityInstance::Complex { subsuper, .. } => subsuper
                .0
                .iter()
                .map(|r| self.record(r, id, domain))
                .collect::<Option<_>>()?,
        };
        let mut h = DefaultHasher::new();
        domain.hash(&mut h);
        atoms.len().hash(&mut h);
        for atom in &atoms {
            self.hash_atom(atom, &mut h)?;
        }
        self.nodes.insert(
            id,
            Node {
                atoms,
                domain,
                digest: h.finish(),
                authored_xyz,
            },
        );
        self.visiting.remove(&id);
        Some(())
    }

    fn hash_atom(&self, atom: &Atom, h: &mut DefaultHasher) -> Option<()> {
        std::mem::discriminant(atom).hash(h);
        match atom {
            Atom::Literal(s) => s.hash(h),
            Atom::Real(value) => {
                let q = crate::numeric::rounded_f64_to_i64(value * GRID)?;
                q.hash(h);
            }
            Atom::Ref(id) => self.nodes.get(id)?.digest.hash(h),
            Atom::List(items) => {
                items.len().hash(h);
                for item in items {
                    self.hash_atom(item, h)?;
                }
            }
        }
        Some(())
    }
}

impl Graph {
    pub(super) fn canonical(
        root: u64,
        entities: &[EntityInstance],
        index: &HashMap<u64, usize>,
        center: [f64; 3],
        scale: f64,
    ) -> Option<Self> {
        let mut best: Option<(u64, Self)> = None;
        let mut ambiguous = false;
        for quarter in 0..4 {
            let mut builder = Builder {
                entities,
                index,
                center,
                quarter,
                scale,
                nodes: HashMap::new(),
                visiting: HashSet::new(),
            };
            builder.node(root, Domain::World)?;
            let digest = builder.nodes.get(&root)?.digest;
            match &best {
                Some((old, _)) if *old < digest => (),
                Some((old, _)) if *old == digest => ambiguous = true,
                _ => {
                    best = Some((
                        digest,
                        Self {
                            root,
                            center,
                            quarter,
                            nodes: builder.nodes,
                        },
                    ));
                    ambiguous = false;
                }
            }
        }
        if ambiguous {
            None
        } else {
            best.map(|(_, graph)| graph)
        }
    }
    pub(super) fn root_digest(&self) -> Option<u64> { Some(self.nodes.get(&self.root)?.digest) }

    pub(super) fn correspond(&self, target: &Self, scale: f64) -> Option<BodyReuse> {
        let mut mapping = HashMap::new();
        let mut reverse = HashMap::new();
        let budget = RESIDUAL / scale.max(1.0);
        if self.nodes.len() != target.nodes.len()
            || !compare_node(
                self,
                self.root,
                target,
                target.root,
                &mut mapping,
                &mut reverse,
                budget,
            )
            || mapping.len() != self.nodes.len()
        {
            return None;
        }
        let exact_values = mapping.iter().all(|(id, other)| {
            self.nodes
                .get(id)
                .zip(target.nodes.get(other))
                .is_some_and(|(a, b)| {
                    a.authored_xyz.map(|v| v.map(f64::to_bits))
                        == b.authored_xyz.map(|v| v.map(f64::to_bits))
                        && exact_atoms(&a.atoms, &b.atoms, &mapping)
                })
        });
        let quarter = (self.quarter + 4 - target.quarter) % 4;
        let old = rotate(self.center, quarter);
        let translation = std::array::from_fn(|i| (target.center[i] - old[i]) * scale);
        if !translation.iter().all(|v| v.is_finite()) {
            return None;
        }
        let x = rotate([1., 0., 0.], quarter);
        let y = rotate([0., 1., 0.], quarter);
        let mut transform = RigidTransform::translation_mm(translation);
        for i in 0..3 {
            transform.matrix[i][0] = x[i];
            transform.matrix[i][1] = y[i];
        }
        Some(BodyReuse {
            representative: self.root,
            transform,
            entities: mapping,
            exact_values,
        })
    }
}

fn exact_atoms(a: &[Atom], b: &[Atom], map: &HashMap<u64, u64>) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|(x, y)| match (x, y) {
            (Atom::Ref(i), Atom::Ref(j)) => map.get(i) == Some(j),
            (Atom::Real(i), Atom::Real(j)) => i.to_bits() == j.to_bits(),
            (Atom::Literal(i), Atom::Literal(j)) => i == j,
            (Atom::List(i), Atom::List(j)) => exact_atoms(i, j, map),
            _ => false,
        })
}

fn compare_node(
    a: &Graph,
    aid: u64,
    b: &Graph,
    bid: u64,
    map: &mut HashMap<u64, u64>,
    reverse: &mut HashMap<u64, u64>,
    budget: f64,
) -> bool {
    if let Some(prior) = map.get(&aid) {
        return *prior == bid;
    }
    if reverse.contains_key(&bid) {
        return false;
    }
    let (Some(ar), Some(br)) = (a.nodes.get(&aid), b.nodes.get(&bid)) else {
        return false;
    };
    if ar.domain != br.domain {
        return false;
    }
    map.insert(aid, bid);
    reverse.insert(bid, aid);
    compare_list(a, &ar.atoms, b, &br.atoms, map, reverse, budget)
}

fn compare_list(
    a: &Graph,
    aa: &[Atom],
    b: &Graph,
    bb: &[Atom],
    map: &mut HashMap<u64, u64>,
    reverse: &mut HashMap<u64, u64>,
    budget: f64,
) -> bool {
    aa.len() == bb.len()
        && aa.iter().zip(bb).all(|(x, y)| match (x, y) {
            (Atom::Ref(i), Atom::Ref(j)) => compare_node(a, *i, b, *j, map, reverse, budget),
            (Atom::Real(i), Atom::Real(j)) => (i - j).abs() <= budget,
            (Atom::Literal(i), Atom::Literal(j)) => i == j,
            (Atom::List(i), Atom::List(j)) => compare_list(a, i, b, j, map, reverse, budget),
            _ => false,
        })
}
