use std::{env, fs};
use std::path::{Path, PathBuf};
use std::str::FromStr;
use regex::Regex;
use toml::Value;

#[allow(dead_code)]
pub struct Settings {
    pub elec_screen: bool,
    pub inter_entropy: bool,
    pub radius_type: usize,
    pub r_cutoff: f64,
    pub fix_pbc: bool,
    pub calc_mm: bool,
    pub calc_pbsa: bool,
    pub gmx_path: Option<String>,
    pub cfac: f64,
    pub fadd: f64,
    pub df: f64,
    pub chg_m: usize,
    pub pymol_path: Option<String>,
    pub n_kernels: usize,
    pub debug_mode: bool,
    /// Stop with a non-zero exit code when a PB/SA frame fails instead of
    /// counting it as zero and continuing.
    pub exit_on_error: bool,
    /// Run the MM pairwise kernel on the GPU.  Falls back to the CPU path
    /// when no suitable GPU is found.
    pub use_gpu: bool,
    /// GPU floating-point precision for the MM kernel and the PB multigrid
    /// solver: "fp64" (default, double precision, requires SHADER_F64,
    /// excludes some AMD drivers) or "fp32" (single precision, works on all
    /// GPUs including AMD and integrated, ~2-4x faster on consumer cards).
    pub gpu_precision: String,
    /// Use the optimized PB paths: slab-bucketed + parallel coefficient
    /// fill (SAS marking, flat loops, harmonic-mean smoothing), the GPU
    /// buffer pool with on-device work-vector zeroing, and the cached
    /// prolongation weights.  Turning this off falls back to the plain
    /// serial fill and fresh per-solve GPU buffers.
    pub pb_fast_path: bool,
    pub last_opened: String,
}

impl Settings {
    pub fn new() -> Settings {
        Settings {
            elec_screen: true,
            inter_entropy: true,
            radius_type: 3,
            r_cutoff: 0.0,
            fix_pbc: true,
            gmx_path: None,
            calc_mm: true,
            calc_pbsa: true,
            cfac: 1.5,
            fadd: 5.0,
            df: 0.5,
            chg_m: 0,
            pymol_path: None,
            n_kernels: 1,
            debug_mode: false,
            exit_on_error: false,
            use_gpu: false,
            gpu_precision: "fp64".to_string(),
            pb_fast_path: false,
            last_opened: String::new(),
        }
    }

    pub fn from(settings_file: &PathBuf) -> Settings {
        let settings_file = fs::read_to_string(settings_file).unwrap();
        let settings_file = Regex::new(r"\\").unwrap().replace_all(settings_file.as_str(), "/").to_string();
        let setting_values: Value = toml::from_str(settings_file.as_str()).expect("Error with settings.ini's grammar.");
        let default_settings = Settings::new();
        
        // Read settings
        let elec_screen = parse_param(&setting_values, "do_elec_screen", "\"y\"".to_string());
        let elec_screen = get_settings_bool(&elec_screen);
        let inter_entropy = parse_param(&setting_values, "do_inter_entropy", "\"y\"".to_string());
        let inter_entropy = get_settings_bool(&inter_entropy);
        let radius_type = parse_param(&setting_values, "radius_type", default_settings.radius_type);
        let r_cutoff = parse_param(&setting_values, "r_cutoff", default_settings.r_cutoff);
        let r_cutoff = if r_cutoff == 0.0 {
            f64::INFINITY
        } else {
            r_cutoff
        };
        let fix_pbc = parse_param(&setting_values, "fix_pbc", "\"y\"".to_string());
        let fix_pbc = get_settings_bool(&fix_pbc);
        let gmx_path = parse_path_param(&setting_values, "gmx_path");
        let calc_mm = parse_param_any(&setting_values, &["mm", "calc_mm"], "\"y\"".to_string());
        let calc_mm = get_settings_bool(&calc_mm);
        let calc_pbsa = parse_param_any(&setting_values, &["pbsa", "calc_pbsa"], "\"y\"".to_string());
        let calc_pbsa = get_settings_bool(&calc_pbsa);
        let cfac = parse_param(&setting_values, "cfac", default_settings.cfac);
        let fadd = parse_param(&setting_values, "fadd", default_settings.fadd);
        let df = parse_param(&setting_values, "df", default_settings.df);
        let chg_m = parse_param(&setting_values, "chg_m", 0);
        let pymol_path = parse_param(&setting_values, "pymol_path", "".to_string());
        let pymol_path = Some(pymol_path.trim_start_matches('\"').trim_end_matches('\"').to_string());
        let n_kernels = parse_param(&setting_values, "n_kernels", default_settings.n_kernels);
        // debug mode preserves intermediate files, which the default run
        // should not do: an absent key means off, like Settings::new().
        let debug_mode = parse_param(&setting_values, "debug_mode", "\"n\"".to_string());
        let debug_mode = get_settings_bool(&debug_mode);
        let exit_on_error = parse_param(&setting_values, "exit_on_error", "\"n\"".to_string());
        let exit_on_error = get_settings_bool(&exit_on_error);
        let use_gpu = parse_param(&setting_values, "use_gpu", "\"n\"".to_string());
        let use_gpu = get_settings_bool(&use_gpu);
        let gpu_precision = parse_param(&setting_values, "gpu_precision", "\"fp64\"".to_string());
        let gpu_precision = gpu_precision.trim_matches('"').to_string();
        // pb_fast_path is off unless the key turns it on, like Settings::new()
        // and the pb_fast_path = "n" line of the shipped settings.ini.
        let pb_fast_path = parse_param(&setting_values, "pb_fast_path", "\"n\"".to_string());
        let pb_fast_path = get_settings_bool(&pb_fast_path);
        let last_opened = parse_param(&setting_values, "last_opened", "\"\"".to_string());
        let last_opened = last_opened[1..last_opened.len() - 1].to_string();

        Settings {
            elec_screen,
            inter_entropy,
            radius_type,
            r_cutoff,
            fix_pbc,
            gmx_path,
            calc_mm,
            calc_pbsa,
            cfac,
            fadd,
            df,
            chg_m,
            pymol_path,
            n_kernels,
            debug_mode,
            exit_on_error,
            use_gpu,
            gpu_precision,
            pb_fast_path,
            last_opened,
        }
    }
}

pub fn get_settings_in_use() -> Option<PathBuf> {
    if Path::new("settings.ini").is_file() {
        Some(Path::new("settings.ini").to_path_buf())
    } else {
        let settings_file = get_base_settings();
        if settings_file.is_file() {
            Some(settings_file)
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn value_from(text: &str) -> Value {
        toml::from_str(text).unwrap()
    }

    #[test]
    fn calculation_flags_read_ini_names() {
        let value = value_from("mm = \"n\"\npbsa = \"y\"\n");
        let mm = parse_param_any(&value, &["mm", "calc_mm"], "\"y\"".to_string());
        let pbsa = parse_param_any(&value, &["pbsa", "calc_pbsa"], "\"y\"".to_string());
        assert_eq!(get_settings_bool(&mm), false);
        assert_eq!(get_settings_bool(&pbsa), true);
    }

    #[test]
    fn calculation_flags_accept_legacy_names() {
        let value = value_from("calc_mm = \"y\"\ncalc_pbsa = \"n\"\n");
        let mm = parse_param_any(&value, &["mm", "calc_mm"], "\"y\"".to_string());
        let pbsa = parse_param_any(&value, &["pbsa", "calc_pbsa"], "\"y\"".to_string());
        assert_eq!(get_settings_bool(&mm), true);
        assert_eq!(get_settings_bool(&pbsa), false);
    }

    #[test]
    fn calculation_flags_default_to_enabled() {
        let value = value_from("gmx_path = \"gmx\"\n");
        let mm = parse_param_any(&value, &["mm", "calc_mm"], "\"y\"".to_string());
        let pbsa = parse_param_any(&value, &["pbsa", "calc_pbsa"], "\"y\"".to_string());
        assert_eq!(get_settings_bool(&mm), true);
        assert_eq!(get_settings_bool(&pbsa), true);
    }

    #[test]
    fn settings_ini_flags_drive_calculation_switches() {
        let path = std::env::temp_dir().join("s_mmpbsa_settings_test.ini");
        fs::write(&path, "mm = \"n\"\npbsa = \"y\"\n").unwrap();
        let settings = Settings::from(&path);
        fs::remove_file(&path).ok();
        assert!(!settings.calc_mm);
        assert!(settings.calc_pbsa);
    }

    #[test]
    fn gmx_path_is_off_unless_configured() {
        let unset = value_from("mm = \"y\"\n");
        assert_eq!(parse_path_param(&unset, "gmx_path"), None);
        let empty = value_from("gmx_path = \"\"\n");
        assert_eq!(parse_path_param(&empty, "gmx_path"), None);
        let set = value_from("gmx_path = \"/opt/gromacs/bin/gmx\"\n");
        assert_eq!(
            parse_path_param(&set, "gmx_path"),
            Some("/opt/gromacs/bin/gmx".to_string())
        );
    }

    #[test]
    fn settings_without_gmx_path_disable_gromacs() {
        let path = std::env::temp_dir().join("s_mmpbsa_settings_no_gmx.ini");
        fs::write(&path, "mm = \"y\"\n").unwrap();
        let settings = Settings::from(&path);
        fs::remove_file(&path).ok();
        assert!(settings.gmx_path.is_none());
    }

    #[test]
    fn debug_mode_defaults_to_off() {
        // An absent key must not silently enable the debug mode (the pre-1.0.2
        // default was "y", which kept intermediate files for every run).
        let path = std::env::temp_dir().join("s_mmpbsa_settings_debug_off.ini");
        fs::write(&path, "mm = \"y\"\n").unwrap();
        let settings = Settings::from(&path);
        fs::remove_file(&path).ok();
        assert!(!settings.debug_mode);
        assert!(!settings.exit_on_error);
    }

    #[test]
    fn debug_mode_can_be_enabled_and_exit_on_error_parsed() {
        let path = std::env::temp_dir().join("s_mmpbsa_settings_debug_on.ini");
        fs::write(&path, "debug_mode = \"y\"\nexit_on_error = \"y\"\n").unwrap();
        let settings = Settings::from(&path);
        fs::remove_file(&path).ok();
        assert!(settings.debug_mode);
        assert!(settings.exit_on_error);
    }

    #[test]
    fn use_gpu_defaults_to_cpu_and_can_be_enabled() {
        let path = std::env::temp_dir().join("s_mmpbsa_settings_use_gpu.ini");
        fs::write(&path, "mm = \"y\"\n").unwrap();
        let settings = Settings::from(&path);
        fs::remove_file(&path).ok();
        assert!(!settings.use_gpu, "use_gpu must default to CPU");

        fs::write(&path, "use_gpu = \"y\"\n").unwrap();
        let settings = Settings::from(&path);
        fs::remove_file(&path).ok();
        assert!(settings.use_gpu);
    }

    #[test]
    fn pb_fast_path_defaults_off_and_can_be_enabled() {
        // An absent key must mean the same as the "n" of the shipped
        // settings.ini (the pre-1.4.2 default was "y").
        let settings = Settings::new();
        assert!(!settings.pb_fast_path, "pb_fast_path must default to off");

        let path = std::env::temp_dir().join("s_mmpbsa_settings_pb_fast.ini");
        fs::write(&path, "mm = \"y\"\n").unwrap();
        let settings = Settings::from(&path);
        fs::remove_file(&path).ok();
        assert!(!settings.pb_fast_path, "an absent pb_fast_path key must default to off");

        fs::write(&path, "pb_fast_path = \"y\"\n").unwrap();
        let settings = Settings::from(&path);
        fs::remove_file(&path).ok();
        assert!(settings.pb_fast_path);
    }

    #[test]
    fn bool_values_cannot_panic_on_malformed_settings() {
        // TOML bools and short values used to slice out of bounds.
        assert!(!get_settings_bool(&"0".to_string()));
        assert!(!get_settings_bool(&"true".to_string()));
        assert!(!get_settings_bool(&String::new()));
        assert!(get_settings_bool(&"\"y\"".to_string()));
        assert!(get_settings_bool(&"\"Y\"".to_string()));
        assert!(get_settings_bool(&"\"yes\"".to_string()));
        assert!(!get_settings_bool(&"\"n\"".to_string()));
    }
}

fn parse_param<T: FromStr>(setting_values: &Value, key: &str, default: T) -> T {
    match setting_values.get(key) {
        Some(v) => v.to_string().parse::<T>().unwrap_or(default),
        None => default
    }
}

/// Reads a path setting.  A missing key and an empty value both mean "not
/// configured", so a setting only has to be written into settings.ini when it
/// is actually needed.
fn parse_path_param(setting_values: &Value, key: &str) -> Option<String> {
    let value = setting_values.get(key)?.as_str()?.trim();
    if value.is_empty() {
        None
    } else {
        Some(value.to_string())
    }
}

/// Like `parse_param`, but tries a list of key names so both the current
/// settings.ini names (`mm` / `pbsa`) and legacy names (`calc_mm` /
/// `calc_pbsa`) are accepted.
fn parse_param_any<T: FromStr>(setting_values: &Value, keys: &[&str], default: T) -> T {
    for key in keys {
        if let Some(v) = setting_values.get(key) {
            return v.to_string().parse::<T>().unwrap_or(default);
        }
    }
    default
}

pub fn get_base_settings() -> PathBuf {
    env::current_exe()
            .expect("Cannot get current s_mmpbsa program path.")
            .parent().expect("Cannot get current s_mmpbsa program directory.")
            .join("settings.ini")
}

fn get_settings_bool(item: &String) -> bool {
    // The value arrives as the TOML rendering, so strings still carry their
    // quotes; trim them instead of slicing bytes, which would panic on a
    // short or unquoted value (e.g. `debug_mode = 0`).
    let s = item.trim().trim_matches('"');
    s.starts_with('y') || s.starts_with('Y')
}
