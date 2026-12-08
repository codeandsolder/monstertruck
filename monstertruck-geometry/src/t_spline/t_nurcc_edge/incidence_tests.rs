use super::*;

fn point(index: usize) -> Arc<RwLock<TnurccControlPoint<()>>> {
    Arc::new(RwLock::new(TnurccControlPoint::new(index, ())))
}

fn face(index: usize) -> Arc<RwLock<TnurccFace<()>>> {
    Arc::new(RwLock::new(TnurccFace {
        index,
        edge: None,
        corners: [const { None }; 4],
    }))
}

fn edge(
    index: usize,
    origin: &Arc<RwLock<TnurccControlPoint<()>>>,
    dest: &Arc<RwLock<TnurccControlPoint<()>>>,
    face_left: &Arc<RwLock<TnurccFace<()>>>,
    face_right: Option<&Arc<RwLock<TnurccFace<()>>>>,
) -> Arc<RwLock<TnurccEdge<()>>> {
    Arc::new(RwLock::new(TnurccEdge {
        index,
        connections: [const { None }; 4],
        face_left: Some(Arc::clone(face_left)),
        face_right: face_right.map(Arc::clone),
        origin: Arc::clone(origin),
        dest: Arc::clone(dest),
        knot_interval: 1.0,
    }))
}

#[test]
fn rejects_inconsistent_face_orientation_without_mutation() {
    let origin = point(0);
    let common = face(0);
    let first = edge(0, &origin, &point(1), &common, None);
    let other = edge(1, &origin, &point(2), &common, None);

    assert!(matches!(
        TnurccEdge::connect(&first, &other),
        Err(Error::TnurccBadConnectionConditions(0, 1))
    ));
    assert!(first.read().connections.iter().all(Option::is_none));
    assert!(other.read().connections.iter().all(Option::is_none));
    assert!(matches!(
        TnurccEdge::connect(&first, &first),
        Err(Error::TnurccBadConnectionConditions(0, 0))
    ));
}

#[test]
fn connects_both_shared_endpoints_on_each_face() {
    let origin = point(0);
    let dest = point(1);
    let left = face(0);
    let right = face(1);
    let first = edge(0, &origin, &dest, &left, Some(&right));
    let other = edge(1, &dest, &origin, &left, Some(&right));

    assert!(TnurccEdge::connect(&first, &other).is_ok());
    for direction in CONNECTIONS {
        assert!(
            first
                .read()
                .connection(direction)
                .is_some_and(|edge| Arc::ptr_eq(&edge, &other))
        );
        assert!(
            other
                .read()
                .connection(direction)
                .is_some_and(|edge| Arc::ptr_eq(&edge, &first))
        );
    }
    // Break the intentionally bidirectional Arc connections.
    first.write().connections.fill_with(|| None);
    other.write().connections.fill_with(|| None);
}

#[test]
fn distinct_objects_with_equal_indices_are_not_shared() {
    let first = edge(0, &point(0), &point(1), &face(0), None);
    let other = edge(1, &point(1), &point(0), &face(0), None);

    assert!(first.read().common_point(&other).is_none());
    assert!(first.read().common_face(&other).is_none());
    assert!(TnurccEdge::connect(&first, &other).is_err());
}
