use polytool_mcp::command_line::{help_text, parse_args, StartupMode, BIN_NAME};
use polytool_mcp::PolynomialToolsServer;
use rmcp::{transport::stdio, ServiceExt};

fn version_text() -> String {
    format!("{} {}", BIN_NAME, polytool_mcp::build_version())
}

#[tokio::main]
async fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().collect();
    let (config, threads) = match parse_args(&args) {
        Ok(StartupMode::Help) => {
            print!("{}", help_text());
            return Ok(());
        }
        Ok(StartupMode::Version) => {
            println!("{}", version_text());
            return Ok(());
        }
        Ok(StartupMode::Serve(config, threads)) => (config, threads),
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
    let service = PolynomialToolsServer::with_report_store(config)
        .serve(stdio())
        .await?;
    service.waiting().await?;
    Ok(())
}
