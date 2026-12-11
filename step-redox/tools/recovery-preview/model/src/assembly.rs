//! Compact definition DAG, lazy occurrence navigation and physical placement.

use std::{
    collections::{HashMap, HashSet},
    slice::Iter,
};

use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};

#[derive(Debug, Serialize, Deserialize)]
pub struct Product {
    pub key: String,
    pub name: String,
    pub identifier: String,
    pub representation: String,
    pub bodies: Vec<String>,
    pub usages: Vec<Usage>,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct Usage {
    pub key: String,
    pub child: String,
    pub name: String,
    /// Row-major child-to-parent rigid transformation in millimetres.
    pub transform_mm: Option<[[f64; 4]; 4]>,
    pub diagnostic: Option<String>,
}

#[derive(Debug, Serialize, Deserialize)]
pub struct AssemblySection {
    pub section: usize,
    pub roots: Vec<String>,
    pub products: Vec<Product>,
    pub notes: Vec<String>,
}

type Matrix = [[f64; 4]; 4];

const IDENTITY: Matrix = [
    [1., 0., 0., 0.],
    [0., 1., 0., 0.],
    [0., 0., 1., 0.],
    [0., 0., 0., 1.],
];

fn multiply(left: Matrix, right: Matrix) -> Matrix {
    std::array::from_fn(|row| {
        std::array::from_fn(|column| (0..4).map(|k| left[row][k] * right[k][column]).sum())
    })
}

fn first_name<'a>(names: &[&'a str]) -> &'a str {
    names
        .iter()
        .copied()
        .find(|name| !name.is_empty())
        .unwrap_or_default()
}

#[derive(Debug, Serialize)]
pub struct OccurrenceInfo<'a> {
    pub root: &'a str,
    pub path: Vec<&'a str>,
    pub label: String,
    pub product: &'a str,
    pub representation: &'a str,
    pub body: Option<&'a str>,
    pub transform_mm: Option<Matrix>,
    pub diagnostics: Vec<String>,
}

impl OccurrenceInfo<'_> {
    /// Transform a definition-space point to assembly-root millimetres.
    #[must_use = "Use the computed model result"]
    pub fn center_in_root_mm(&self, center: [f64; 3]) -> Option<[f64; 3]> {
        let matrix = self.transform_mm?;
        let point = [center[0], center[1], center[2], 1.];
        let result = std::array::from_fn(|row| {
            matrix[row]
                .iter()
                .zip(point)
                .map(|(a, b)| a * b)
                .sum::<f64>()
        });
        result
            .iter()
            .all(|value| value.is_finite())
            .then_some(result)
    }
}

/// Projection of one visible occurrence; never serializes a complete
/// product or its siblings into every row.
#[derive(Debug, Serialize)]
pub struct OccurrenceRow<'a> {
    pub path: Vec<&'a str>,
    pub path_key: String,
    pub depth: usize,
    pub body: Option<&'a str>,
    pub select_body: Option<&'a str>,
    pub id: &'a str,
    pub label: String,
    pub title: String,
    pub expandable: bool,
}

impl<'a> OccurrenceRow<'a> {
    fn product(
        product: &'a Product,
        usage: Option<&'a Usage>,
        path: &[&'a str],
        expandable: bool,
    ) -> Self {
        let label = first_name(&[
            usage.map_or("", |usage| usage.name.as_str()),
            &product.name,
            &product.identifier,
            &product.key,
        ]);
        Self {
            path: path.to_vec(),
            path_key: path.join("/"),
            depth: path.len().saturating_sub(1),
            body: None,
            select_body: (product.bodies.len() == 1).then(|| product.bodies[0].as_str()),
            id: usage.map_or(product.key.as_str(), |usage| usage.key.as_str()),
            label: label.to_owned(),
            title: format!("{} · {}", product.name, product.key),
            expandable,
        }
    }

    fn body(product: &'a Product, body: &'a str, path: &[&'a str]) -> Self {
        Self {
            path: path.to_vec(),
            path_key: format!("{}/{body}", path.join("/")),
            depth: path.len(),
            body: Some(body),
            select_body: Some(body),
            id: body,
            label: format!("Solid {body}"),
            title: format!("{} · {body}", product.name),
            expandable: false,
        }
    }
}

#[derive(Debug, Serialize)]
pub struct AssemblyRows<'a> {
    pub rows: Vec<OccurrenceRow<'a>>,
    pub more: bool,
}

#[derive(Debug, Serialize)]
pub struct AssemblyMetadata<'a> {
    pub roots: &'a [String],
    pub notes: &'a [String],
    pub has_usages: bool,
}

/// Retained definition index. Occurrence paths name usages, not definitions;
/// repeated product uses therefore share geometry while retaining identity.
#[derive(Debug, Default)]
pub struct AssemblyIndex {
    products: HashMap<String, Product>,
    roots: Vec<String>,
    notes: Vec<String>,
}

impl AssemblyIndex {
    /// Consume parsed sections without expanding their occurrence graph.
    ///
    /// # Errors
    /// Repeated product keys would make authored occurrence identity ambiguous.
    pub fn new(sections: Vec<AssemblySection>) -> Result<Self> {
        let mut index = Self::default();
        for section in sections {
            for product in section.products {
                let key = product.key.clone();
                ensure!(
                    index.products.insert(key.clone(), product).is_none(),
                    "duplicate assembly product {key}"
                );
            }
            index.roots.extend(section.roots);
            index.notes.extend(section.notes);
        }
        Ok(index)
    }

    #[must_use = "Use the computed model result"]
    pub fn metadata(&self) -> AssemblyMetadata<'_> {
        AssemblyMetadata {
            roots: &self.roots,
            notes: &self.notes,
            has_usages: self
                .products
                .values()
                .any(|product| !product.usages.is_empty()),
        }
    }

    /// Compose only the selected occurrence's child-to-root placement.
    #[must_use = "Use the computed model result"]
    pub fn occurrence(&self, path: &[String], body: Option<&str>) -> Option<OccurrenceInfo<'_>> {
        let (root, usages) = path.split_first()?;
        let mut product = self.products.get(root)?;
        if !self.roots.contains(root) {
            return None;
        }
        let root = product.key.as_str();
        let mut matrix = Some(IDENTITY);
        let mut names = vec![first_name(&[
            &product.name,
            &product.identifier,
            &product.key,
        ])];
        let mut diagnostics = Vec::new();
        let mut resolved_path = vec![root];
        for id in usages {
            let usage = product.usages.iter().find(|usage| usage.key == *id)?;
            product = self.products.get(&usage.child)?;
            resolved_path.push(usage.key.as_str());
            names.push(first_name(&[&usage.name, &product.name, &product.key]));
            matrix = matrix
                .zip(usage.transform_mm)
                .map(|(left, right)| multiply(left, right));
            if let Some(message) = &usage.diagnostic {
                diagnostics.push(format!("{id}: {message}"));
            }
        }
        if matrix.is_some_and(|matrix| !matrix.iter().flatten().all(|value| value.is_finite())) {
            matrix = None;
            diagnostics.push("Composed placement is not finite.".to_owned());
        }
        let body = match body {
            Some(body) => Some(product.bodies.iter().find(|key| *key == body)?.as_str()),
            None => None,
        };
        Some(OccurrenceInfo {
            root,
            path: resolved_path,
            label: names.join(" / "),
            product: &product.key,
            representation: &product.representation,
            body,
            transform_mm: matrix,
            diagnostics,
        })
    }

    /// Visit at most the requested number of rows plus one lookahead.
    /// Traversal cursors retain only the current path and its iterator stack,
    /// not a pending list of every sibling. Cyclic edges are displayed as
    /// leaves, preventing invalid authored cycles from expanding forever.
    #[must_use = "Use the computed model result"]
    pub fn rows(&self, expanded: &HashSet<String>, query: &str, limit: usize) -> AssemblyRows<'_> {
        let query = query.trim().to_lowercase();
        let filter = (!query.is_empty()).then(|| Filter::new(self, &query));
        let mut traversal = Traversal::new(self, expanded, filter);
        let rows = traversal.by_ref().take(limit).collect();
        AssemblyRows {
            rows,
            more: traversal.next().is_some(),
        }
    }
}

struct Filter<'a> {
    products: HashSet<&'a str>,
    usages: HashSet<&'a str>,
}

impl<'a> Filter<'a> {
    fn new(index: &'a AssemblyIndex, query: &str) -> Self {
        let mut products = HashSet::new();
        let mut usages = HashSet::new();
        let mut parents: HashMap<&str, Vec<&str>> = HashMap::new();
        for product in index.products.values() {
            let key = product.key.as_str();
            let text = [
                product.name.as_str(),
                &product.identifier,
                key,
                &product.representation,
            ]
            .into_iter()
            .chain(product.bodies.iter().map(String::as_str))
            .collect::<Vec<_>>()
            .join(" ")
            .to_lowercase();
            if text.contains(query) {
                products.insert(key);
            }
            for usage in &product.usages {
                parents.entry(&usage.child).or_default().push(key);
                if format!("{} {}", usage.key, usage.name)
                    .to_lowercase()
                    .contains(query)
                {
                    usages.insert(usage.key.as_str());
                    products.insert(key);
                }
            }
        }
        let mut pending = products.iter().copied().collect::<Vec<_>>();
        while let Some(key) = pending.pop() {
            for &parent in parents.get(key).into_iter().flatten() {
                if products.insert(parent) {
                    pending.push(parent);
                }
            }
        }
        Self { products, usages }
    }
}

enum Child<'a> {
    Product {
        key: &'a str,
        usage: Option<&'a Usage>,
        matched: bool,
    },
    Body {
        product: &'a Product,
        body: &'a str,
    },
}

enum Cursor<'a> {
    Roots(Iter<'a, String>),
    Product {
        product: &'a Product,
        bodies: Iter<'a, String>,
        usages: Iter<'a, Usage>,
        matched: bool,
    },
}

impl<'a> Cursor<'a> {
    fn product(product: &'a Product, matched: bool) -> Self {
        Self::Product {
            product,
            bodies: product.bodies.iter(),
            usages: product.usages.iter(),
            matched,
        }
    }

    fn next(&mut self, filter: Option<&Filter<'a>>) -> Option<Child<'a>> {
        match self {
            Self::Roots(roots) => roots
                .find(|root| filter.is_none_or(|filter| filter.products.contains(root.as_str())))
                .map(|root| Child::Product {
                    key: root,
                    usage: None,
                    matched: false,
                }),
            Self::Product {
                product,
                bodies,
                usages,
                matched,
            } => {
                if let Some(body) = bodies.next() {
                    return Some(Child::Body { product, body });
                }
                for usage in usages {
                    let matched = *matched
                        || filter.is_some_and(|filter| filter.usages.contains(usage.key.as_str()));
                    if filter.is_none_or(|filter| {
                        matched || filter.products.contains(usage.child.as_str())
                    }) {
                        return Some(Child::Product {
                            key: &usage.child,
                            usage: Some(usage),
                            matched,
                        });
                    }
                }
                None
            }
        }
    }
}

struct Traversal<'a, 'e> {
    index: &'a AssemblyIndex,
    expanded: &'e HashSet<String>,
    filter: Option<Filter<'a>>,
    stack: Vec<Cursor<'a>>,
    path: Vec<&'a str>,
    active: HashSet<&'a str>,
}

impl<'a, 'e> Traversal<'a, 'e> {
    fn new(
        index: &'a AssemblyIndex,
        expanded: &'e HashSet<String>,
        filter: Option<Filter<'a>>,
    ) -> Self {
        Self {
            index,
            expanded,
            filter,
            stack: vec![Cursor::Roots(index.roots.iter())],
            path: Vec::new(),
            active: HashSet::new(),
        }
    }
}

impl<'a> Iterator for Traversal<'a, '_> {
    type Item = OccurrenceRow<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(cursor) = self.stack.last_mut() {
            match cursor.next(self.filter.as_ref()) {
                None => {
                    if let Some(Cursor::Product { product, .. }) = self.stack.pop() {
                        self.active.remove(product.key.as_str());
                        self.path.pop();
                    }
                }
                Some(Child::Body { product, body }) => {
                    return Some(OccurrenceRow::body(product, body, &self.path));
                }
                Some(Child::Product {
                    key,
                    usage,
                    matched,
                }) => {
                    let Some(product) = self.index.products.get(key) else {
                        continue;
                    };
                    self.path
                        .push(usage.map_or(product.key.as_str(), |usage| usage.key.as_str()));
                    let expandable = !self.active.contains(key)
                        && (!product.bodies.is_empty() || !product.usages.is_empty());
                    let row = OccurrenceRow::product(product, usage, &self.path, expandable);
                    if expandable
                        && (self.filter.is_some() || self.expanded.contains(&row.path_key))
                    {
                        self.active.insert(product.key.as_str());
                        self.stack.push(Cursor::product(product, matched));
                    } else {
                        self.path.pop();
                    }
                    return Some(row);
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::Context;

    fn usage(key: &str, child: &str, name: &str) -> Usage {
        Usage {
            key: key.to_owned(),
            child: child.to_owned(),
            name: name.to_owned(),
            transform_mm: Some(IDENTITY),
            diagnostic: None,
        }
    }

    fn product(key: &str, name: &str, bodies: &[&str], usages: Vec<Usage>) -> Product {
        Product {
            key: key.to_owned(),
            name: name.to_owned(),
            identifier: String::new(),
            representation: format!("{key}:representation"),
            bodies: bodies.iter().map(|body| (*body).to_owned()).collect(),
            usages,
        }
    }

    fn index(root: &str, products: Vec<Product>) -> Result<AssemblyIndex> {
        AssemblyIndex::new(vec![AssemblySection {
            section: 0,
            roots: vec![root.to_owned()],
            products,
            notes: Vec::new(),
        }])
    }

    #[test]
    fn exponentially_repeated_dag_search_is_bounded_and_preserves_paths() -> Result<()> {
        // More than 2^50 occurrences, only 51 authored definitions.
        let products = (0..=50)
            .map(|id| {
                let key = id.to_string();
                if id == 50 {
                    product(&key, "leaf", &["body"], Vec::new())
                } else {
                    let child = (id + 1).to_string();
                    product(
                        &key,
                        "part",
                        &[],
                        vec![
                            usage(&format!("a{id}"), &child, ""),
                            usage(&format!("b{id}"), &child, ""),
                        ],
                    )
                }
            })
            .collect();
        let model = index("0", products)?;
        let collapsed = model.rows(&HashSet::new(), "", 800);
        assert_eq!(
            collapsed.rows.len(),
            1,
            "collapsed graph visits only its root"
        );
        assert!(!collapsed.more, "collapsed tree has no more visible rows");
        let filtered = model.rows(&HashSet::new(), "  LEAF ", 800);
        assert_eq!(
            filtered.rows.len(),
            800,
            "search honors occurrence row budget"
        );
        assert!(filtered.more, "more occurrences remain");
        let leaf_paths = filtered
            .rows
            .iter()
            .filter(|row| row.body == Some("body"))
            .map(|row| &row.path_key)
            .collect::<HashSet<_>>();
        assert!(
            leaf_paths.len() > 2,
            "shared definition occurs at distinct leaf paths"
        );
        let first = filtered
            .rows
            .iter()
            .find(|row| row.body == Some("body"))
            .context("first leaf")?;
        assert_eq!(
            first.path.len(),
            51,
            "leaf retains complete occurrence identity"
        );
        let info = model
            .occurrence(
                &first
                    .path
                    .iter()
                    .map(|part| (*part).to_owned())
                    .collect::<Vec<_>>(),
                first.body,
            )
            .context("valid leaf occurrence")?;
        assert_eq!(info.body, Some("body"), "occurrence resolves authored body");
        Ok(())
    }

    #[test]
    fn wide_assembly_returns_compact_rows_not_copies_of_siblings() -> Result<()> {
        let siblings = (0..100_000)
            .map(|i| usage(&format!("use{i}"), "child", ""))
            .collect();
        let model = index(
            "wide",
            vec![
                product("wide", "wide assembly", &[], siblings),
                product("child", "part", &[], Vec::new()),
            ],
        )?;
        let rows = model.rows(&HashSet::from(["wide".to_owned()]), "", 800);
        assert_eq!(
            rows.rows.len(),
            800,
            "only requested visible rows materialized"
        );
        assert!(rows.more, "remaining siblings available");
        assert_eq!(
            rows.rows[799].path,
            ["wide", "use798"],
            "source sibling order preserved"
        );
        let wire = serde_json::to_vec(&rows)?;
        assert!(
            wire.len() < 250_000,
            "wire rows must not duplicate full product definitions: {} bytes",
            wire.len()
        );
        Ok(())
    }

    #[test]
    fn usage_search_propagates_only_the_matching_occurrence() -> Result<()> {
        let model = index(
            "root",
            vec![
                product(
                    "root",
                    "assembly",
                    &[],
                    vec![
                        usage("u0", "shared", "chosen"),
                        usage("u1", "shared", "other"),
                    ],
                ),
                product("shared", "part", &["solid"], vec![usage("sub", "leaf", "")]),
                product("leaf", "child", &["second"], Vec::new()),
            ],
        )?;
        let rows = model.rows(&HashSet::new(), "chosen", 100);
        let paths = rows
            .rows
            .iter()
            .map(|row| row.path_key.as_str())
            .collect::<Vec<_>>();
        assert_eq!(
            paths,
            [
                "root",
                "root/u0",
                "root/u0/solid",
                "root/u0/sub",
                "root/u0/sub/second"
            ],
            "matching use expands only that occurrence and its descendants"
        );
        assert!(!rows.more, "filtered result complete");
        Ok(())
    }

    #[test]
    fn cycles_and_unresolved_children_do_not_expand_indefinitely() -> Result<()> {
        let model = index(
            "root",
            vec![
                product(
                    "root",
                    "root",
                    &[],
                    vec![usage("u0", "part", ""), usage("bad", "missing", "")],
                ),
                product("part", "part", &[], vec![usage("u1", "root", "")]),
            ],
        )?;
        let rows = model.rows(&HashSet::new(), "root", 100);
        assert_eq!(rows.rows.len(), 3, "cyclic edge shown once as leaf");
        assert!(
            !rows.rows[2].expandable && !rows.more,
            "cycle cannot expand"
        );
        assert!(
            model
                .occurrence(&["root".to_owned(), "bad".to_owned()], None)
                .is_none(),
            "unresolved child cannot become selected"
        );
        Ok(())
    }

    #[test]
    fn placements_compose_in_path_order_and_preserve_unresolved_diagnostics() -> Result<()> {
        let mut outer = usage("outer", "part", "outer use");
        outer.transform_mm = Some([
            [0., -1., 0., 10.],
            [1., 0., 0., 20.],
            [0., 0., 1., 30.],
            [0., 0., 0., 1.],
        ]);
        let mut inner = usage("inner", "leaf", "inner use");
        inner.transform_mm = Some([
            [1., 0., 0., 1.],
            [0., 1., 0., 2.],
            [0., 0., 1., 3.],
            [0., 0., 0., 1.],
        ]);
        let mut bad = usage("bad", "leaf", "");
        bad.transform_mm = None;
        bad.diagnostic = Some("unresolved placement".to_owned());
        let model = index(
            "root",
            vec![
                product("root", "root", &[], vec![outer, bad]),
                product("part", "part", &[], vec![inner]),
                product("leaf", "leaf", &["solid"], Vec::new()),
            ],
        )?;
        let path = ["root", "outer", "inner"].map(str::to_owned);
        let info = model
            .occurrence(&path, Some("solid"))
            .context("valid placed body")?;
        assert_eq!(
            info.label, "root / outer use / inner use",
            "use names remain distinct"
        );
        let actual = info
            .center_in_root_mm([1., 2., 3.])
            .context("composed placement")?;
        assert!(
            actual
                .into_iter()
                .zip([6., 22., 36.])
                .all(|(a, b)| (a - b).abs() < 1e-12),
            "physical root-space center: {actual:?}"
        );
        assert!(
            model.occurrence(&path, Some("foreign")).is_none(),
            "foreign body rejected"
        );
        let bad = model
            .occurrence(&["root", "bad"].map(str::to_owned), Some("solid"))
            .context("unresolved occurrence retained")?;
        assert!(
            bad.transform_mm.is_none() && bad.center_in_root_mm([0.; 3]).is_none(),
            "unresolved placement cannot fabricate geometry"
        );
        assert_eq!(
            bad.diagnostics,
            ["bad: unresolved placement"],
            "authored usage diagnostic preserved"
        );
        Ok(())
    }
}
