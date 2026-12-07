//! Per-cell-type parameters, keyed by type name.

use std::fmt;

use serde::de::{MapAccess, Visitor};
use serde::ser::SerializeMap;
use serde::{Deserialize, Deserializer, Serialize, Serializer};

use crate::cell::{CellType, CellTypes};
use crate::error::{Result, SimulationError};

/// A value per biological cell type, written as a map from type names to values
/// (`{dark: 0.5, light: 0.1}`). Types that are not listed take the default value (0).
///
/// Maps read from a project are normalised to list every declared type, in declaration
/// order, so a saved project shows every value.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TypeMap<T> {
    entries: Vec<(String, T)>,
}

/// A real value per cell type.
pub type TypeValues = TypeMap<f64>;

impl<T: Copy + Default + PartialEq> TypeMap<T> {
    /// An empty map (every type takes the default).
    pub fn new() -> Self {
        Self {
            entries: Vec::new(),
        }
    }

    /// A map with the given entries, in order.
    pub fn from_pairs<'a>(pairs: impl IntoIterator<Item = (&'a str, T)>) -> Self {
        let mut map = Self::new();
        for (name, value) in pairs {
            map.set(name, value);
        }
        map
    }

    /// The value for a type name (the default if absent).
    pub fn get(&self, name: &str) -> T {
        self.entries
            .iter()
            .find(|(n, _)| n == name)
            .map_or_else(T::default, |&(_, v)| v)
    }

    /// Sets the value for a type name.
    pub fn set(&mut self, name: &str, value: T) {
        match self.entries.iter_mut().find(|(n, _)| n == name) {
            Some(entry) => entry.1 = value,
            None => self.entries.push((name.to_owned(), value)),
        }
    }

    /// The entries, in order.
    pub fn entries(&self) -> &[(String, T)] {
        &self.entries
    }

    /// Whether the map has no entry.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Values indexed by [`CellType::index`] (the medium and undeclared indices take the
    /// default).
    pub fn by_type(&self, types: &CellTypes) -> [T; CellType::MAX] {
        let mut out = [T::default(); CellType::MAX];
        for t in types.biological() {
            out[t.index()] = self.get(types.name(t));
        }
        out
    }

    /// Lists every declared type, in declaration order, followed by any undeclared name
    /// (which validation then rejects).
    pub(crate) fn normalize(&mut self, types: &CellTypes) {
        let mut entries: Vec<(String, T)> = types
            .names()
            .iter()
            .map(|n| (n.clone(), self.get(n)))
            .collect();
        for (name, value) in &self.entries {
            if types.id(name).is_none() {
                entries.push((name.clone(), *value));
            }
        }
        self.entries = entries;
    }

    /// Checks that every key names a declared biological type.
    pub(crate) fn check_names(&self, field: &str, types: &CellTypes) -> Result<()> {
        for (name, _) in &self.entries {
            if types.id(name).is_none() {
                return Err(SimulationError::invalid(
                    field,
                    format!(
                        "`{name}` is not a cell type (declared: {})",
                        types.names().join(", ")
                    ),
                ));
            }
        }
        Ok(())
    }
}

impl TypeValues {
    /// Whether every value is zero.
    pub fn is_zero(&self) -> bool {
        self.entries.iter().all(|(_, v)| *v == 0.0)
    }

    /// Checks names, finiteness and, if asked, non-negativity.
    pub(crate) fn validate(
        &self,
        field: &str,
        non_negative: bool,
        types: &CellTypes,
    ) -> Result<()> {
        self.check_names(field, types)?;
        for (_, v) in &self.entries {
            if !v.is_finite() || (non_negative && *v < 0.0) {
                let what = if non_negative {
                    "values must be finite numbers ≥ 0"
                } else {
                    "values must be finite"
                };
                return Err(SimulationError::invalid(field, what));
            }
        }
        Ok(())
    }
}

impl<T: Serialize> Serialize for TypeMap<T> {
    fn serialize<S: Serializer>(&self, serializer: S) -> std::result::Result<S::Ok, S::Error> {
        let mut map = serializer.serialize_map(Some(self.entries.len()))?;
        for (k, v) in &self.entries {
            map.serialize_entry(k, v)?;
        }
        map.end()
    }
}

impl<'de, T: Deserialize<'de>> Deserialize<'de> for TypeMap<T> {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> std::result::Result<Self, D::Error> {
        struct MapVisitor<T>(std::marker::PhantomData<T>);
        impl<'de, T: Deserialize<'de>> Visitor<'de> for MapVisitor<T> {
            type Value = TypeMap<T>;
            fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result {
                f.write_str("a map from cell-type names to values")
            }
            fn visit_map<A: MapAccess<'de>>(
                self,
                mut access: A,
            ) -> std::result::Result<Self::Value, A::Error> {
                let mut entries: Vec<(String, T)> = Vec::new();
                while let Some((key, value)) = access.next_entry::<String, T>()? {
                    if entries.iter().any(|(k, _)| *k == key) {
                        return Err(serde::de::Error::custom(format!(
                            "duplicate cell type `{key}`"
                        )));
                    }
                    entries.push((key, value));
                }
                Ok(TypeMap { entries })
            }
        }
        deserializer.deserialize_map(MapVisitor(std::marker::PhantomData))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalises_to_declared_order_and_serialises_as_a_map() {
        let types = CellTypes::default();
        let mut m: TypeValues = serde_json::from_str(r#"{"light": 2.5}"#).unwrap();
        m.normalize(&types);
        assert_eq!(
            serde_json::to_string(&m).unwrap(),
            r#"{"dark":0.0,"light":2.5}"#
        );
        let by = m.by_type(&types);
        assert_eq!((by[0], by[1], by[2]), (0.0, 0.0, 2.5));
        assert!(serde_json::from_str::<TypeValues>(r#"{"a": 1, "a": 2}"#).is_err());
        let bad: TypeValues = serde_json::from_str(r#"{"blue": 1}"#).unwrap();
        assert!(bad.validate("x", false, &types).is_err());
    }
}
