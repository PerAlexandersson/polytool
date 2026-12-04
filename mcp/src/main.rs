use polytool_mcp::command_line::{help_text, parse_args, StartupMode, BIN_NAME};
use polytool_mcp::PolynomialToolsServer;
use rmcp::{transport::stdio, ServiceExt};

/// How long the process waits, after the client has gone, for tool computations to stop.
const SHUTDOWN_GRACE: std::time::Duration = std::time::Duration::from_secs(2);

fn version_text() -> String {
    format!("{} {}", BIN_NAME, polytool_mcp::build_version())
}

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let (config, threads, max_concurrent_tool_calls) = match parse_args(&args) {
        Ok(StartupMode::Help) => {
            print!("{}", help_text());
            return Ok(());
        }
        Ok(StartupMode::Version) => {
            println!("{}", version_text());
            return Ok(());
        }
        Ok(StartupMode::Serve {
            report_store,
            threads,
            max_concurrent_tool_calls,
        }) => (report_store, threads, max_concurrent_tool_calls),
        Err(message) => {
            eprintln!("error: {message}");
            eprintln!("Try '{BIN_NAME} --help' for usage.");
            std::process::exit(2);
        }
    };

    if let Err(message) = polytool_mcp::parallel_setting::configure_thread_count(threads.as_deref())
    {
        eprintln!("error: {message}");
        std::process::exit(2);
    }
    let max_concurrent_tool_calls =
        match polytool_mcp::tool_execution::configured_max_concurrent_tool_calls(
            max_concurrent_tool_calls.as_deref(),
        ) {
            Ok(count) => count,
            Err(message) => {
                eprintln!("error: {message}");
                std::process::exit(2);
            }
        };
    let runtime = tokio::runtime::Builder::new_multi_thread()
        .enable_all()
        .build()?;
    let result = runtime.block_on(async {
        let service = PolynomialToolsServer::with_report_store(config)
            .with_max_concurrent_tool_calls(max_concurrent_tool_calls)
            .serve(stdio())
            .await?;
        service.waiting().await?;
        anyhow::Ok(())
    });
    // Ending the session interrupts the running computations; one without budget points
    // must not keep the process alive after the client has gone.
    runtime.shutdown_timeout(SHUTDOWN_GRACE);
    result
}
