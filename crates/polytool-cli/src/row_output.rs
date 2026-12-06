//! Streaming output of the rows commands: one locked, buffered standard
//! output, rows written as they are produced, the exact binary container for
//! `--format cbor`, and a quiet exit when the reader closes the pipe early.

use polytool::exact_binary::{ExactBinaryError, RowStreamError};
use std::fmt::Display;
use std::io::{BufWriter, IsTerminal, StdoutLock, Write};

/// The buffered, locked standard output of a rows command.
pub(crate) fn stdout_writer() -> BufWriter<StdoutLock<'static>> {
    BufWriter::with_capacity(1 << 16, std::io::stdout().lock())
}

/// Refuse to write binary output to a terminal.
pub(crate) fn refuse_binary_terminal(command: &str) {
    if std::io::stdout().is_terminal() {
        crate::input::usage_error(
            command,
            "--format cbor writes binary data; redirect standard output to a file or a pipe",
        );
    }
}

/// Exit after an output error: status 141 without a message when the reader
/// closed the pipe (as for SIGPIPE), otherwise the error and status 2.
pub(crate) fn exit_on_output_error(error: &std::io::Error) -> ! {
    if error.kind() == std::io::ErrorKind::BrokenPipe {
        std::process::exit(141);
    }
    eprintln!("failed to write output: {error}");
    std::process::exit(2);
}

/// Exit after an exact binary error, with the broken-pipe rule of
/// [`exit_on_output_error`].
pub(crate) fn exit_on_binary_error(error: ExactBinaryError) -> ! {
    match error {
        ExactBinaryError::Io(error) => exit_on_output_error(&error),
        other => {
            eprintln!("{other}");
            std::process::exit(2);
        }
    }
}

/// Exit after a failed row stream: the source error (status 2) or the
/// output error.  The rows written before the failure stay on stdout.
pub(crate) fn exit_on_row_stream_error<E: Display>(error: RowStreamError<E>) -> ! {
    match error {
        RowStreamError::Source(error) => {
            eprintln!("{error}");
            std::process::exit(2);
        }
        RowStreamError::Binary(error) => exit_on_binary_error(error),
    }
}

/// Write each row of `rows` as text through `format_row`, which appends the
/// row's lines (with their newlines) to the buffer it is given.  A row error
/// is reported after the rows before it have been flushed.
pub(crate) fn stream_text_rows<R, E: Display>(
    rows: impl IntoIterator<Item = Result<R, E>>,
    format_row: impl FnMut(&mut String, usize, &R),
) {
    stream_framed_rows("", "", rows, format_row);
}

/// Stream rows between a header and footer, including for an empty page.
pub(crate) fn stream_framed_rows<R, E: Display>(
    header: &str,
    footer: &str,
    rows: impl IntoIterator<Item = Result<R, E>>,
    mut format_row: impl FnMut(&mut String, usize, &R),
) {
    let mut out = stdout_writer();
    out.write_all(header.as_bytes())
        .unwrap_or_else(|e| exit_on_output_error(&e));
    let mut text = String::new();
    for (offset, row) in rows.into_iter().enumerate() {
        match row {
            Ok(row) => {
                text.clear();
                format_row(&mut text, offset, &row);
                if let Err(error) = out.write_all(text.as_bytes()) {
                    exit_on_output_error(&error);
                }
            }
            Err(error) => {
                if let Err(write_error) = out.flush() {
                    exit_on_output_error(&write_error);
                }
                eprintln!("{error}");
                std::process::exit(2);
            }
        }
    }
    out.write_all(footer.as_bytes())
        .unwrap_or_else(|e| exit_on_output_error(&e));
    if let Err(error) = out.flush() {
        exit_on_output_error(&error);
    }
}
