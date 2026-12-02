//! JSON key renames that stay additive during a transition.
//!
//! A renamed key is written under its new name *and* its old name, and read
//! from either (both present must agree). Types opt in with serde's
//! `#[serde(remote = "Self")]` derive, which generates the plain (new-name)
//! implementation, and a pair of trait implementations that go through
//! [`serialize`] and [`deserialize`] with the list of `(new, old)` names.

use serde::de::{DeserializeOwned, Error as _};
use serde::ser::Error as _;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use serde_json::{Map, Value};

/// Serialize `value` (its plain form `plain`) and add each old key next to its
/// new one.
pub(crate) fn serialize<S: Serializer>(
    plain: Result<Value, serde_json::Error>,
    renames: &[(&str, &str)],
    serializer: S,
) -> Result<S::Ok, S::Error> {
    let mut value = plain.map_err(S::Error::custom)?;
    if let Value::Object(map) = &mut value {
        let mut extended = Map::with_capacity(map.len() + renames.len());
        for (key, item) in std::mem::take(map) {
            let old = renames
                .iter()
                .find(|(new, _)| *new == key)
                .map(|(_, old)| *old);
            if let Some(old) = old {
                extended.insert(old.to_string(), item.clone());
            }
            extended.insert(key, item);
        }
        *map = extended;
    }
    value.serialize(serializer)
}

/// Read an object, map old keys to new ones (an old key next to its new key
/// must carry the same value) and decode the plain form with `plain`.
pub(crate) fn deserialize<'de, D, T>(
    deserializer: D,
    renames: &[(&str, &str)],
    plain: impl FnOnce(Value) -> Result<T, serde_json::Error>,
) -> Result<T, D::Error>
where
    D: Deserializer<'de>,
    T: DeserializeOwned,
{
    let mut map = Map::deserialize(deserializer)?;
    for (new, old) in renames {
        if let Some(item) = map.remove(*old) {
            match map.get(*new) {
                Some(current) if *current != item => {
                    return Err(D::Error::custom(format!(
                        "`{old}` and `{new}` disagree (`{old}` is the older name of `{new}`)"
                    )))
                }
                Some(_) => {}
                None => {
                    map.insert((*new).to_string(), item);
                }
            }
        }
    }
    plain(Value::Object(map)).map_err(D::Error::custom)
}

#[cfg(test)]
mod tests {
    use crate::recurrence::AdaptiveSearchOptions;
    use serde_json::json;

    #[test]
    fn renamed_keys_are_written_twice_and_read_from_either() {
        let options = AdaptiveSearchOptions {
            max_rec_len: 4,
            no_verify: true,
            ..AdaptiveSearchOptions::default()
        };
        let value = serde_json::to_value(&options).unwrap();
        assert_eq!(value["max_recurrence_length"], 4);
        assert_eq!(value["max_rec_len"], 4);
        assert_eq!(value["no_held_out_rows"], true);
        assert_eq!(value["no_verify"], true);
        let back: AdaptiveSearchOptions = serde_json::from_value(value.clone()).unwrap();
        assert_eq!(back.max_rec_len, 4);
        for (keep, drop) in [
            ("max_recurrence_length", "max_rec_len"),
            ("max_rec_len", "max_recurrence_length"),
        ] {
            let mut one = value.clone();
            one.as_object_mut().unwrap().remove(drop);
            one[keep] = json!(7);
            let read: AdaptiveSearchOptions = serde_json::from_value(one).unwrap();
            assert_eq!(read.max_rec_len, 7, "{keep}");
        }
        let mut disagree = value;
        disagree["max_rec_len"] = json!(9);
        let error = serde_json::from_value::<AdaptiveSearchOptions>(disagree).unwrap_err();
        assert!(error.to_string().contains("disagree"), "{error}");
    }
}
