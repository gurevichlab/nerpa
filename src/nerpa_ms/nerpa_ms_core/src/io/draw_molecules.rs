use std::collections::HashMap;
use std::path::Path;
use serde::Serialize;
use crate::data_types::common_types::LogOdds;
use crate::data_types::config::CandidateGenerationConfig;
use crate::data_types::{hmm::BGC_ID, parsed_rban_record::Parsed_rBAN_Record};
use crate::algo::gen_new_variants::Altered_rBAN_Record;
use crate::io::output::{OutputItem, OutputItemTemplateFree};
use anyhow::{anyhow, bail, Context};

#[derive(Debug, Clone, Serialize)]
struct ItemForDrawnigTemplateBased {
    bgc_id: BGC_ID,
    original: Parsed_rBAN_Record,
    original_score: LogOdds,
    new_variant: Altered_rBAN_Record,
}

#[derive(Debug, Clone, Serialize)]
struct ItemForDrawnigTemplateFree {
    bgc_id: BGC_ID,
    new_variant: Altered_rBAN_Record,
}

#[derive(Debug, Clone, Serialize)]
enum ItemForDrawing {
    TemplateBased(ItemForDrawnigTemplateBased),
    TemplateFree(ItemForDrawnigTemplateFree),
}

pub fn draw_output_variants(
	output_items: &[OutputItem],
	nerpa_root: &Path,
	output_dir: &Path,
) -> anyhow::Result<()> {
    if let Some((first_item, remaining_items)) = output_items.split_first() {
        let expected_variant = std::mem::discriminant(first_item);
        assert!(
            remaining_items
                .iter()
                .all(|item| std::mem::discriminant(item) == expected_variant),
            "Mixing TemplateBased and TemplateFree output items \
             is currently not supported. All output items must be of the same type."
        );
    }
    

    let mut items_for_drawing: Vec<ItemForDrawing> = Vec::new();
    for output_item in output_items {
        match output_item {
            OutputItem::TemplateBased(item) => {
                for new_variant in &item.new_variants {
                    let original_record = &item.original_record;
                    items_for_drawing.push(ItemForDrawing::TemplateBased(
                        ItemForDrawnigTemplateBased {
                            bgc_id: item.bgc_variant_id.bgc_id.clone(),
                            original: (*original_record).clone(),
                            original_score: item.original_score,
                            new_variant: (*new_variant).clone(),
                        }));
                }
            },

            OutputItem::TemplateFree(item) => {
                for new_variant in &item.new_variants {
                    items_for_drawing.push(ItemForDrawing::TemplateFree(
                        ItemForDrawnigTemplateFree {
                            bgc_id: item.bgc_variant_id.bgc_id.clone(),
                            new_variant: (*new_variant).clone(),
                        }));
                }
            },
        }
    }
                
    log::info!(
        "Created {} items for drawing...",
        items_for_drawing.len()
    );

    let json_output = serde_json::to_string(&items_for_drawing)
        .context("Failed to serialize items for drawing")?;

    let cwd = std::env::current_dir().context("Failed to get current directory")?;
    let output_dir_abs = if output_dir.is_absolute() {
	    output_dir.to_path_buf()
    } else {
	    cwd.join(output_dir)
    };
    let json_output_path = output_dir_abs.join("items_for_drawing.json");
    if let Some(parent) = json_output_path.parent() {
	    std::fs::create_dir_all(parent)
	        .with_context(|| format!("Failed to create parent directory for {}", json_output_path.display()))?;
    }
    std::fs::write(&json_output_path, json_output)
	    .with_context(|| format!("Failed to write {}", json_output_path.display()))?;

    let drawing_script = nerpa_root
	    .join("scripts")
        .join("for_rust_core")
	    .join("draw_nerpa_ms_variants.py");

    let mut cmd = std::process::Command::new("conda");
    let nerpa_root_abs = cwd.join(nerpa_root);
    let conda_env = nerpa_root_abs.join("envs").join("nerpa");

    cmd.args(["run", "--no-capture-output", "--prefix"]).arg(&conda_env);
    cmd.args(["--", "python"]).arg(cwd.join(&drawing_script));
    cmd.arg("--input_json").arg(&json_output_path);
    cmd.arg("--output_dir").arg(&output_dir_abs);

    cmd.current_dir(&nerpa_root_abs);
    cmd.env("PYTHONPATH", &nerpa_root_abs);

    let output = cmd.output()
	    .with_context(|| format!("Failed to execute drawing script at {}",
				                 drawing_script.display()))?;


    let stderr = String::from_utf8_lossy(&output.stderr);
    let stdout = String::from_utf8_lossy(&output.stdout);
    if output.status.success() {
	log::info!("Drawing script completed successfully.");
	log::debug!("Drawing script stdout:\n{stdout}");
	log::debug!("Drawing script stderr:\n{stderr}");
    } else {
        bail!(
            "Drawing script failed (exit={}):\n--- stdout ---\n{}\n--- stderr ---\n{}",
            output.status,
            stdout,
            stderr
        );
    }
    Ok(())
}
