//! Cloud/cluster cost estimator reading `<job>.telemetry.json` and a user-supplied `prices.toml`.
//!
//! No prices are hardcoded in OpenQC.

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Deserialize)]
pub struct PriceTable {
    #[serde(default = "default_currency")]
    pub currency: String,
    #[serde(default)]
    pub vcpu_hour: f64,
    #[serde(default)]
    pub ram_gb_hour: f64,
    #[serde(default)]
    pub gpu_hour: f64,
    #[serde(default)]
    pub disk_gb_month: f64,
    #[serde(default)]
    pub flat_instance_hour: f64,
}

fn default_currency() -> String {
    "USD".to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CostEstimate {
    pub currency: String,
    pub vcpu_cost: f64,
    pub ram_cost: f64,
    pub gpu_cost: f64,
    pub disk_cost: f64,
    pub flat_instance_cost: f64,
    pub total_cost: f64,
}

/// Minimal dependency-free parser for flat `key = value` `prices.toml`.
pub fn parse_prices_toml(text: &str) -> Result<PriceTable, String> {
    let mut table = PriceTable {
        currency: default_currency(),
        vcpu_hour: 0.0,
        ram_gb_hour: 0.0,
        gpu_hour: 0.0,
        disk_gb_month: 0.0,
        flat_instance_hour: 0.0,
    };
    for (idx, raw) in text.lines().enumerate() {
        let line = raw.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let Some((k, v)) = line.split_once('=') else {
            return Err(format!("prices.toml:{}: expected key = value", idx + 1));
        };
        let key = k.trim();
        let val = v.trim();
        match key {
            "currency" => table.currency = val.trim_matches('"').trim_matches('\'').to_string(),
            "vcpu_hour" => table.vcpu_hour = parse_pos(val, key, idx + 1)?,
            "ram_gb_hour" => table.ram_gb_hour = parse_pos(val, key, idx + 1)?,
            "gpu_hour" => table.gpu_hour = parse_pos(val, key, idx + 1)?,
            "disk_gb_month" => table.disk_gb_month = parse_pos(val, key, idx + 1)?,
            "flat_instance_hour" => table.flat_instance_hour = parse_pos(val, key, idx + 1)?,
            other => return Err(format!("prices.toml:{}: unknown key '{other}'", idx + 1)),
        }
    }
    Ok(table)
}

fn parse_pos(val: &str, key: &str, line_no: usize) -> Result<f64, String> {
    let x: f64 = val
        .parse()
        .map_err(|_| format!("prices.toml:{line_no}: invalid float for '{key}': {val}"))?;
    if !x.is_finite() || x < 0.0 {
        return Err(format!(
            "prices.toml:{line_no}: '{key}' must be finite and >= 0"
        ));
    }
    Ok(x)
}

/// Compute cost breakdown from a `telemetry.json` JSON value and a parsed [`PriceTable`].
pub fn estimate_cost(telemetry_json: &serde_json::Value, prices: &PriceTable) -> CostEstimate {
    let cb = &telemetry_json["cost_basis"];
    let wall_hours = cb["wall_hours"].as_f64().unwrap_or(0.0);
    let vcpu_hours_billed = cb["vcpu_hours_billed"].as_f64().unwrap_or(0.0);
    let ram_gb_hours = cb["ram_gb_hours"].as_f64().unwrap_or(0.0);
    let gpu_hours = cb["gpu_hours"].as_f64().unwrap_or(0.0);
    let disk_gb_written = cb["disk_gb_written"].as_f64().unwrap_or(0.0);
    let disk_gb_months = disk_gb_written * (wall_hours / (24.0 * 30.0));

    let vcpu_cost = vcpu_hours_billed * prices.vcpu_hour;
    let ram_cost = ram_gb_hours * prices.ram_gb_hour;
    let gpu_cost = gpu_hours * prices.gpu_hour;
    let disk_cost = disk_gb_months * prices.disk_gb_month;
    let flat_instance_cost = wall_hours * prices.flat_instance_hour;
    let total_cost = vcpu_cost + ram_cost + gpu_cost + disk_cost + flat_instance_cost;
    CostEstimate {
        currency: prices.currency.clone(),
        vcpu_cost,
        ram_cost,
        gpu_cost,
        disk_cost,
        flat_instance_cost,
        total_cost,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_prices_and_computes_cost() {
        let p = parse_prices_toml(
            r#"
# test
currency = "USD"
vcpu_hour = 0.10
ram_gb_hour = 0.01
gpu_hour = 1.00
disk_gb_month = 0.10
flat_instance_hour = 0.05
"#,
        )
        .expect("parse");
        let t = serde_json::json!({
            "cost_basis": {
                "wall_hours": 1.0,
                "vcpu_hours_billed": 4.0,
                "ram_gb_hours": 2.0,
                "gpu_hours": 0.5,
                "disk_gb_written": 0.0
            }
        });
        let est = estimate_cost(&t, &p);
        assert!((est.total_cost - 0.97).abs() < 1.0e-12);
    }
}
