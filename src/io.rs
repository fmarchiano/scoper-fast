use csv::{QuoteStyle, ReaderBuilder, WriterBuilder};
use std::error::Error;

pub fn read_airr_tsv(paths: &[&str]) -> Result<(Vec<String>, Vec<Vec<String>>), Box<dyn Error>> {
    let mut headers: Option<Vec<String>> = None;
    let mut rows: Vec<Vec<String>> = Vec::new();

    for path in paths {
        let mut rdr = ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(true)
            .from_path(path)?;

        let file_headers: Vec<String> = rdr.headers()?.iter().map(|s| s.to_string()).collect();

        match &headers {
            None => {
                headers = Some(file_headers);
            }
            Some(existing) => {
                if *existing != file_headers {
                    return Err(format!(
                        "Header mismatch in {}: expected {} columns, got {}",
                        path,
                        existing.len(),
                        file_headers.len()
                    )
                    .into());
                }
            }
        }

        let n_cols = headers.as_ref().unwrap().len();
        for result in rdr.records() {
            let record = result?;
            let mut row: Vec<String> = record.iter().map(|s| s.to_string()).collect();
            // Pad short rows with empty strings
            row.resize(n_cols, String::new());
            rows.push(row);
        }
    }

    let headers = headers.unwrap_or_default();
    Ok((headers, rows))
}

pub fn write_airr_tsv(
    path: &str,
    headers: &[String],
    rows: &[Vec<String>],
) -> Result<(), Box<dyn Error>> {
    let mut wtr = WriterBuilder::new()
        .delimiter(b'\t')
        .quote_style(QuoteStyle::Never)
        .from_path(path)?;

    wtr.write_record(headers)?;
    for row in rows {
        wtr.write_record(row)?;
    }
    wtr.flush()?;
    Ok(())
}
