use crate::topo_impls::{connect_edges, connect_raw_wires, connect_vertices, connect_wires};
use crate::topo_traits::{Connector, GeometricMapping, MultiSweep, SweepClosure};
use monstertruck_topology::{Edge, Face, Result, Shell, Solid, Vertex, Wire};

// A closed sweep joins its final mapped layer to the original topology,
// never a geometrically coincident clone. Open sweeps return the last layer
// so a face or shell can reuse that exact topology as its terminal cap.
fn sweep_layers<T>(
    mut cursor: T,
    division: usize,
    closing_layer: Option<&T>,
    mut map: impl FnMut(&T) -> T,
    mut connect: impl FnMut(&T, &T),
) -> T {
    let mapped_layers = division.saturating_sub(usize::from(closing_layer.is_some()));
    for _ in 0..mapped_layers {
        let next = map(&cursor);
        connect(&cursor, &next);
        cursor = next;
    }
    if let Some(initial) = closing_layer {
        connect(&cursor, initial);
    }
    cursor
}

impl<P, C, T, Pc, Cc> MultiSweep<T, Pc, Cc, Wire<P, C>> for Vertex<P>
where
    P: Clone,
    C: Clone,
    T: GeometricMapping<P> + Copy,
    Pc: Connector<P, C>,
{
    fn multi_sweep(
        &self,
        trans: T,
        point_connector: Pc,
        _: Cc,
        division: usize,
        closure: SweepClosure,
    ) -> Wire<P, C> {
        let point_mapping = trans.mapping();
        let connect_points = point_connector.connector();
        let mut wire = Wire::default();
        sweep_layers(
            self.clone(),
            division,
            (closure == SweepClosure::Closed).then_some(self),
            |vertex| vertex.mapped(&point_mapping),
            |front, back| wire.push_back(connect_vertices(front, back, &connect_points)),
        );
        wire
    }
}

impl<P, C, S, T, Pc, Cc> MultiSweep<T, Pc, Cc, Shell<P, C, S>> for Edge<P, C>
where
    P: Clone,
    C: Clone,
    S: Clone,
    T: GeometricMapping<P> + GeometricMapping<C> + Copy,
    Pc: Connector<P, C>,
    Cc: Connector<C, S>,
{
    fn multi_sweep(
        &self,
        trans: T,
        point_connector: Pc,
        curve_connector: Cc,
        division: usize,
        closure: SweepClosure,
    ) -> Shell<P, C, S> {
        let point_mapping = GeometricMapping::<P>::mapping(trans);
        let curve_mapping = GeometricMapping::<C>::mapping(trans);
        let connect_points = point_connector.connector();
        let connect_curves = curve_connector.connector();
        let mut shell = Shell::default();
        sweep_layers(
            self.clone(),
            division,
            (closure == SweepClosure::Closed).then_some(self),
            |edge| edge.mapped(&point_mapping, &curve_mapping),
            |front, back| shell.push(connect_edges(front, back, &connect_points, &connect_curves)),
        );
        shell
    }
}

impl<P, C, S, T, Pc, Cc> MultiSweep<T, Pc, Cc, Shell<P, C, S>> for Wire<P, C>
where
    P: Clone,
    C: Clone,
    S: Clone,
    T: GeometricMapping<P> + GeometricMapping<C> + Copy,
    Pc: Connector<P, C>,
    Cc: Connector<C, S>,
{
    fn multi_sweep(
        &self,
        trans: T,
        point_connector: Pc,
        curve_connector: Cc,
        division: usize,
        closure: SweepClosure,
    ) -> Shell<P, C, S> {
        let point_mapping = GeometricMapping::<P>::mapping(trans);
        let curve_mapping = GeometricMapping::<C>::mapping(trans);
        let connect_points = point_connector.connector();
        let connect_curves = curve_connector.connector();
        let mut shell = Shell::default();
        sweep_layers(
            self.clone(),
            division,
            (closure == SweepClosure::Closed).then_some(self),
            |wire| wire.mapped(&point_mapping, &curve_mapping),
            |front, back| {
                shell.extend(connect_wires(front, back, &connect_points, &connect_curves));
            },
        );
        shell
    }
}

impl<P, C, S, T, Pc, Cc> MultiSweep<T, Pc, Cc, Solid<P, C, S>> for Face<P, C, S>
where
    P: Clone,
    C: Clone,
    S: Clone,
    T: GeometricMapping<P> + GeometricMapping<C> + GeometricMapping<S> + Copy,
    Pc: Connector<P, C>,
    Cc: Connector<C, S>,
{
    fn multi_sweep(
        &self,
        trans: T,
        point_connector: Pc,
        curve_connector: Cc,
        division: usize,
        closure: SweepClosure,
    ) -> Solid<P, C, S> {
        if closure == SweepClosure::Closed {
            return Solid::new_unchecked(
                self.boundaries()
                    .iter()
                    .map(|wire| {
                        wire.multi_sweep(trans, point_connector, curve_connector, division, closure)
                    })
                    .collect(),
            );
        }
        let point_mapping = &GeometricMapping::<P>::mapping(trans);
        let curve_mapping = &GeometricMapping::<C>::mapping(trans);
        let surface_mapping = &GeometricMapping::<S>::mapping(trans);
        let connect_points = &point_connector.connector();
        let connect_curves = &curve_connector.connector();
        let mut shell = Shell::from(vec![self.inverse()]);
        let face_cursor = sweep_layers(
            self.clone(),
            division,
            None,
            |face| face.mapped(point_mapping, curve_mapping, surface_mapping),
            |front, back| {
                let biter0 = front.boundary_iters().into_iter().flatten();
                let biter1 = back.boundary_iters().into_iter().flatten();
                shell.extend(connect_raw_wires(
                    biter0,
                    biter1,
                    connect_points,
                    connect_curves,
                ));
            },
        );
        shell.push(face_cursor);
        // Spec 012 U4, same as `sweep.rs`: infallible trait output, so the
        // construction is stated rather than profile-switched.
        Solid::new_unchecked(vec![shell])
    }
}

impl<P, C, S, T, Pc, Cc> MultiSweep<T, Pc, Cc, Vec<Result<Solid<P, C, S>>>> for Shell<P, C, S>
where
    P: Clone,
    C: Clone,
    S: Clone,
    T: GeometricMapping<P> + GeometricMapping<C> + GeometricMapping<S> + Copy,
    Pc: Connector<P, C>,
    Cc: Connector<C, S>,
{
    fn multi_sweep(
        &self,
        trans: T,
        point_connector: Pc,
        curve_connector: Cc,
        division: usize,
        closure: SweepClosure,
    ) -> Vec<Result<Solid<P, C, S>>> {
        let point_mapping = &GeometricMapping::<P>::mapping(trans);
        let curve_mapping = &GeometricMapping::<C>::mapping(trans);
        let surface_mapping = &GeometricMapping::<S>::mapping(trans);
        let connect_points = &point_connector.connector();
        let connect_curves = &curve_connector.connector();
        self.connected_components()
            .into_iter()
            .map(move |shell| {
                if closure == SweepClosure::Closed {
                    return Solid::new(
                        shell
                            .extract_boundaries()
                            .iter()
                            .map(|wire| {
                                wire.multi_sweep(
                                    trans,
                                    point_connector,
                                    curve_connector,
                                    division,
                                    closure,
                                )
                            })
                            .collect(),
                    );
                }
                let mut bdry: Self = shell.face_iter().map(Face::inverse).collect();
                let mut shell_cursor = sweep_layers(
                    shell,
                    division,
                    None,
                    |layer| layer.mapped(point_mapping, curve_mapping, surface_mapping),
                    |front, back| {
                        let bdries0 = front.extract_boundaries();
                        let bdries1 = back.extract_boundaries();
                        let biter0 = bdries0.iter().flat_map(Wire::edge_iter);
                        let biter1 = bdries1.iter().flat_map(Wire::edge_iter);
                        bdry.extend(connect_wires(
                            biter0,
                            biter1,
                            connect_points,
                            connect_curves,
                        ));
                    },
                );
                bdry.append(&mut shell_cursor);
                Solid::new(vec![bdry])
            })
            .collect()
    }
}
