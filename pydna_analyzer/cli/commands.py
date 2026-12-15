"""CLI command definitions for PyDNA Analyzer."""

from __future__ import annotations

import json
from pathlib import Path
from typing import TYPE_CHECKING

import typer
from rich.panel import Panel
from rich.progress import Progress, SpinnerColumn, TextColumn
from rich.table import Table

from pydna_analyzer import __version__
from pydna_analyzer.cli.display import (
    CATEGORY_ICONS,
    console,
    load_dataset_with_progress,
    print_ancestry_results,
    print_clinical_summary,
    print_pgx_results,
    print_prs_result,
)
from pydna_analyzer.clinical.analyzer import AnalysisResult, ClinicalAnalyzer
from pydna_analyzer.core.data_loader import DataFormat, load_dna_data
from pydna_analyzer.reports.html_report import generate_html_report
from pydna_analyzer.reports.json_export import export_to_json
from pydna_analyzer.reports.serializers import (
    serialize_ancestry_result,
    serialize_pgx_result,
    serialize_prs_result,
)

if TYPE_CHECKING:
    from pydna_analyzer.ancestry.estimator import AncestryResult
    from pydna_analyzer.pharmacogenomics.models import PGxResult
    from pydna_analyzer.polygenic import PRSResult


def _version_callback(value: bool) -> None:
    """Show version and exit."""
    if value:
        console.print(f"[bold blue]PyDNA Analyzer[/] version {__version__}")
        raise typer.Exit()


def _generate_ai_report(
    result: AnalysisResult,
    style: str,
    provider: str | None,
    model: str | None,
    output_path: Path | None,
    quiet: bool,
) -> None:
    """Generate AI-powered natural language report."""
    from pydna_analyzer.ai import AIReportGenerator, LLMProvider, ReportStyle, get_client

    valid_styles = ["technical", "consumer", "both"]
    if style not in valid_styles:
        console.print(
            f"[red]Invalid AI style: {style}. Choose from: {', '.join(valid_styles)}[/]"
        )
        raise typer.Exit(1)

    try:
        llm_provider = None
        if provider:
            try:
                llm_provider = LLMProvider(provider.lower())
            except ValueError as e:
                console.print(
                    f"[red]Unknown provider: {provider}. Choose 'openai' or 'anthropic'[/]"
                )
                raise typer.Exit(1) from e

        client = get_client(provider=llm_provider, model=model)

        if not quiet:
            model_text = f" ({client.model})" if hasattr(client, "model") else ""
            console.print(
                f"[green]✓[/] Using {client.provider.value.title()}{model_text} for AI report"
            )

    except ValueError as e:
        console.print(f"[red]AI Error: {e}[/]")
        console.print("[dim]Set OPENAI_API_KEY or ANTHROPIC_API_KEY environment variable[/]")
        raise typer.Exit(1) from e
    except ImportError as e:
        console.print(f"[red]Missing dependency: {e}[/]")
        console.print("[dim]Install with: uv add openai  or  uv add anthropic[/]")
        raise typer.Exit(1) from e

    generator = AIReportGenerator(client)

    if style == "both":
        styles_to_generate = [ReportStyle.TECHNICAL, ReportStyle.CONSUMER]
    else:
        styles_to_generate = [
            ReportStyle.TECHNICAL if style == "technical" else ReportStyle.CONSUMER
        ]

    for report_style in styles_to_generate:
        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            console=console,
            transient=True,
        ) as progress:
            progress.add_task(f"Generating {report_style.value} AI report...", total=None)
            try:
                report = generator.generate(result, style=report_style)
            except Exception as e:
                console.print(f"[red]Error generating AI report: {e}[/]")
                raise typer.Exit(1) from e

        if output_path:
            if style == "both":
                stem = output_path.stem
                suffix = output_path.suffix or ".md"
                final_path = output_path.parent / f"{stem}_{report_style.value}{suffix}"
            else:
                final_path = output_path

            with final_path.open("w") as f:
                f.write(report)
            console.print(
                f"[green]✓[/] {report_style.value.title()} AI report saved to {final_path}"
            )
        else:
            console.print()
            console.print(
                Panel.fit(
                    f"[bold blue]🤖 AI-Generated {report_style.value.title()} Report[/]",
                    border_style="blue",
                )
            )
            console.print()
            from rich.markdown import Markdown

            console.print(Markdown(report))


def register_commands(app: typer.Typer) -> None:
    """Register all CLI commands on the given Typer app."""

    @app.callback()
    def main(
        version: bool = typer.Option(
            False,
            "--version",
            "-v",
            callback=_version_callback,
            is_eager=True,
            help="Show version",
        ),
    ) -> None:
        """PyDNA Analyzer: Comprehensive personal genomics toolkit."""

    @app.command()
    def analyze(
        filepath: Path = typer.Argument(
            ...,
            help="Path to DNA data file (AncestryDNA, 23andMe, MyHeritage, or VCF)",
            exists=True,
        ),
        format: str | None = typer.Option(
            None,
            "--format",
            "-f",
            help="Data format (auto-detected if not specified): ancestrydna, 23andme, myheritage, vcf",
        ),
        sample: str | None = typer.Option(
            None,
            "--sample",
            "-s",
            help="VCF sample name or 0-based index (VCF files only)",
        ),
        include_filtered: bool = typer.Option(
            False,
            "--include-filtered",
            help="Include non-PASS VCF variants (VCF files only)",
        ),
        run_all: bool = typer.Option(
            False,
            "--all",
            help="Run full-genome pipeline (Clinical + APOE + PGx + Experimental Ancestry)",
        ),
        prs_weights: Path | None = typer.Option(
            None,
            "--prs-weights",
            help="Optional PRS weights CSV/PGS file to include in the report",
            exists=True,
        ),
        prs_name: str | None = typer.Option(
            None,
            "--prs-name",
            help="Display name for PRS score when --prs-weights is provided",
        ),
        bootstrap: int = typer.Option(
            100,
            "--bootstrap",
            "-b",
            help="Bootstrap iterations for ancestry confidence intervals (used with --all)",
        ),
        output: Path | None = typer.Option(
            None,
            "--output",
            "-o",
            help="Output file path (JSON or HTML based on extension)",
        ),
        html: bool = typer.Option(
            False,
            "--html",
            help="Generate interactive offline HTML report",
        ),
        json_output: bool = typer.Option(
            False,
            "--json",
            help="Output results as JSON",
        ),
        quiet: bool = typer.Option(
            False,
            "--quiet",
            "-q",
            help="Minimal output",
        ),
        ai_report: bool = typer.Option(
            False,
            "--ai",
            help="Generate AI-powered natural language report",
        ),
        ai_style: str = typer.Option(
            "consumer",
            "--ai-style",
            help="AI report style: 'technical', 'consumer', or 'both'",
        ),
        ai_provider: str | None = typer.Option(
            None,
            "--ai-provider",
            help="LLM provider: 'openai' or 'anthropic' (auto-detected if not set)",
        ),
        ai_model: str | None = typer.Option(
            None,
            "--ai-model",
            help="LLM model name to use with the selected provider",
        ),
        ai_output: Path | None = typer.Option(
            None,
            "--ai-output",
            help="Output path for AI report (defaults to console)",
        ),
    ) -> None:
        """
        Analyze DNA data for clinical variants (or full genome with --all).

        Examples:
            pydna-analyzer analyze AncestryDNA.txt
            pydna-analyzer analyze AncestryDNA.txt --all --html -o full_report.html
            pydna-analyzer analyze data.vcf --sample HG00096 --json -o results.json
            pydna-analyzer analyze data.txt --ai --ai-style consumer
        """
        data_format = DataFormat.AUTO
        if format:
            try:
                data_format = DataFormat(format.lower())
            except ValueError as e:
                console.print(f"[red]Unknown format: {format}[/]")
                raise typer.Exit(1) from e

        dataset = load_dataset_with_progress(
            filepath,
            data_format,
            sample=sample,
            include_filtered=include_filtered,
        )

        if not quiet:
            console.print(f"[green]✓[/] Loaded {dataset.snp_count:,} SNPs from {filepath.name}")

        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            console=console,
            transient=True,
        ) as progress:
            progress.add_task("Analyzing clinical variants...", total=None)
            result = ClinicalAnalyzer().analyze(dataset)

        if not quiet:
            console.print(f"[green]✓[/] Found {result.variants_found} clinical variants")

        pgx_result: PGxResult | None = None
        ancestry_result: AncestryResult | None = None
        prs_results: list[PRSResult] | None = None

        if run_all:
            from pydna_analyzer.pharmacogenomics import PGxAnalyzer

            with Progress(
                SpinnerColumn(),
                TextColumn("[progress.description]{task.description}"),
                console=console,
                transient=True,
            ) as progress:
                progress.add_task("Running pharmacogenomics analysis...", total=None)
                pgx_result = PGxAnalyzer().analyze(dataset)

            if not quiet:
                console.print(f"[green]✓[/] {pgx_result.summary}")

            try:
                from pydna_analyzer.ancestry import AncestryAnalyzer

                with Progress(
                    SpinnerColumn(),
                    TextColumn("[progress.description]{task.description}"),
                    console=console,
                    transient=True,
                ) as progress:
                    progress.add_task("Estimating ancestry composition...", total=None)
                    ancestry_result = AncestryAnalyzer(n_bootstrap=bootstrap).analyze(dataset)

                if not quiet:
                    console.print(
                        f"[green]✓[/] Matched {ancestry_result.snps_used} / "
                        f"{ancestry_result.snps_available} ancestry markers"
                    )
            except ImportError:
                if not quiet:
                    console.print(
                        "[yellow]⚠ Skipping ancestry (install scipy via: uv sync --extra ancestry)[/]"
                    )

        if prs_weights is not None:
            from pydna_analyzer.polygenic import PRSCalculator

            with Progress(
                SpinnerColumn(),
                TextColumn("[progress.description]{task.description}"),
                console=console,
                transient=True,
            ) as progress:
                progress.add_task("Calculating polygenic risk score...", total=None)
                prs_res = PRSCalculator().calculate_from_file(
                    dataset, prs_weights, score_name=prs_name
                )
                prs_results = [prs_res]

            if not quiet:
                console.print(
                    f"[green]✓[/] PRS ({prs_res.score_name}): {prs_res.raw_score:.4f} "
                    f"({prs_res.coverage_percent} coverage)"
                )

        if json_output or (output and output.suffix == ".json"):
            json_path = (
                output
                if output and output.suffix == ".json"
                else Path("pydna_analyzer_results.json")
            )
            export_to_json(
                result,
                json_path,
                pgx_result=pgx_result,
                ancestry_result=ancestry_result,
                prs_results=prs_results,
            )
            console.print(f"[green]✓[/] Results saved to {json_path}")

        if html or (output and output.suffix == ".html"):
            html_path = (
                output
                if output and output.suffix == ".html"
                else Path("pydna_analyzer_report.html")
            )
            generate_html_report(
                result,
                html_path,
                pgx_result=pgx_result,
                ancestry_result=ancestry_result,
                prs_results=prs_results,
            )
            console.print(f"[green]✓[/] HTML report saved to {html_path}")

        if ai_report:
            _generate_ai_report(
                result=result,
                style=ai_style,
                provider=ai_provider,
                model=ai_model,
                output_path=ai_output,
                quiet=quiet,
            )

        if not quiet and not json_output and not ai_report:
            print_clinical_summary(result)
            if pgx_result is not None:
                print_pgx_results(pgx_result)
            if prs_results:
                for prs_res in prs_results:
                    print_prs_result(prs_res)
            if ancestry_result is not None and ancestry_result.snps_used > 0:
                print_ancestry_results(ancestry_result)

    @app.command()
    def info(
        filepath: Path = typer.Argument(
            ...,
            help="Path to DNA data file",
            exists=True,
        ),
        sample: str | None = typer.Option(
            None,
            "--sample",
            "-s",
            help="VCF sample name or 0-based index (VCF files only)",
        ),
        include_filtered: bool = typer.Option(
            False,
            "--include-filtered",
            help="Include non-PASS VCF variants (VCF files only)",
        ),
    ) -> None:
        """Show information about a DNA data file."""
        try:
            dataset = load_dna_data(
                filepath,
                sample=sample,
                include_filtered=include_filtered,
            )
        except Exception as e:
            console.print(f"[red]Error: {e}[/]")
            raise typer.Exit(1) from e

        console.print(
            Panel.fit(
                f"[bold]File:[/] {filepath.name}\n"
                f"[bold]Format:[/] {dataset.format.value}\n"
                f"[bold]SNPs:[/] {dataset.snp_count:,}",
                title="📄 File Information",
            )
        )

    @app.command()
    def variants() -> None:
        """List all clinical variants in the database."""
        from pydna_analyzer.clinical.variants import CLINICAL_VARIANTS

        table = Table(title="📚 Clinical Variants Database", show_lines=True)
        table.add_column("rsID", style="cyan")
        table.add_column("Gene", style="green")
        table.add_column("Name")
        table.add_column("Category")
        table.add_column("Evidence")

        for rsid, variant in CLINICAL_VARIANTS.items():
            icon = CATEGORY_ICONS.get(variant.category, "📌")
            evidence_style = "green" if variant.evidence.value == "strong" else "yellow"
            table.add_row(
                rsid,
                variant.gene,
                variant.name,
                f"{icon} {variant.category.value}",
                f"[{evidence_style}]{variant.evidence.value}[/]",
            )

        console.print(table)
        console.print(f"\n[dim]Total: {len(CLINICAL_VARIANTS)} variants[/]")

    @app.command()
    def prs(
        filepath: Path = typer.Argument(
            ...,
            help="Path to DNA data file",
            exists=True,
        ),
        weights: Path = typer.Option(
            ...,
            "--weights",
            "-w",
            help="Path to weights file (CSV or PGS Catalog format)",
            exists=True,
        ),
        name: str | None = typer.Option(
            None,
            "--name",
            "-n",
            help="Name for this score (defaults to filename)",
        ),
        sample: str | None = typer.Option(
            None,
            "--sample",
            "-s",
            help="VCF sample name or 0-based index (VCF files only)",
        ),
        include_filtered: bool = typer.Option(
            False,
            "--include-filtered",
            help="Include non-PASS VCF variants (VCF files only)",
        ),
        output: Path | None = typer.Option(
            None,
            "--output",
            "-o",
            help="Output JSON file path",
        ),
    ) -> None:
        """Calculate polygenic risk score from weights file."""
        from pydna_analyzer.polygenic import PRSCalculator

        dataset = load_dataset_with_progress(
            filepath,
            sample=sample,
            include_filtered=include_filtered,
        )
        console.print(f"[green]✓[/] Loaded {dataset.snp_count:,} SNPs")

        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            console=console,
            transient=True,
        ) as progress:
            progress.add_task("Calculating polygenic risk score...", total=None)
            try:
                result = PRSCalculator().calculate_from_file(dataset, weights, score_name=name)
            except Exception as e:
                console.print(f"[red]Error calculating PRS: {e}[/]")
                raise typer.Exit(1) from e

        print_prs_result(result)

        if output:
            with output.open("w") as f:
                json.dump(serialize_prs_result(result), f, indent=2)
            console.print(f"\n[green]✓[/] Results saved to {output}")

        console.print()
        console.print("[dim]Note: Polygenic scores are for research/educational purposes only.[/]")

    @app.command()
    def pgx(
        filepath: Path = typer.Argument(
            ...,
            help="Path to DNA data file (AncestryDNA, 23andMe, MyHeritage, or VCF)",
            exists=True,
        ),
        gene: str | None = typer.Option(
            None,
            "--gene",
            "-g",
            help="Analyze a single gene (e.g. CYP2C19)",
        ),
        sample: str | None = typer.Option(
            None,
            "--sample",
            "-s",
            help="VCF sample name or 0-based index (VCF files only)",
        ),
        include_filtered: bool = typer.Option(
            False,
            "--include-filtered",
            help="Include non-PASS VCF variants (VCF files only)",
        ),
        output: Path | None = typer.Option(
            None,
            "--output",
            "-o",
            help="Output JSON file path",
        ),
    ) -> None:
        """Pharmacogenomics analysis: star alleles, metabolizer phenotypes, drug recommendations."""
        from pydna_analyzer.pharmacogenomics import PGxAnalyzer, PGxResult

        dataset = load_dataset_with_progress(
            filepath,
            sample=sample,
            include_filtered=include_filtered,
        )
        console.print(f"[green]✓[/] Loaded {dataset.snp_count:,} SNPs from {filepath.name}")

        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            console=console,
            transient=True,
        ) as progress:
            progress.add_task("Running pharmacogenomics analysis...", total=None)
            analyzer = PGxAnalyzer()
            if gene:
                single_result = analyzer.analyze_gene(dataset, gene.upper())
                if single_result is None:
                    console.print(f"[red]Unknown gene: {gene}[/]")
                    console.print(
                        f"[dim]Available genes: {', '.join(sorted(analyzer.gene_definitions))}[/]"
                    )
                    raise typer.Exit(1)
                result = PGxResult(
                    gene_results=[single_result],
                    total_genes_tested=1,
                    total_snps_tested=single_result.snps_tested,
                    total_snps_missing=single_result.snps_missing,
                )
            else:
                result = analyzer.analyze(dataset)

        print_pgx_results(result)

        if output:
            with output.open("w") as f:
                json.dump(serialize_pgx_result(result), f, indent=2)
            console.print(f"\n[green]✓[/] Results saved to {output}")

    @app.command()
    def ancestry(
        filepath: Path = typer.Argument(
            ...,
            help="Path to DNA data file (AncestryDNA, 23andMe, MyHeritage, or VCF)",
            exists=True,
        ),
        sample: str | None = typer.Option(
            None,
            "--sample",
            "-s",
            help="VCF sample name or 0-based index (VCF files only)",
        ),
        include_filtered: bool = typer.Option(
            False,
            "--include-filtered",
            help="Include non-PASS VCF variants (VCF files only)",
        ),
        output: Path | None = typer.Option(
            None,
            "--output",
            "-o",
            help="Output JSON file path",
        ),
        bootstrap: int = typer.Option(
            100,
            "--bootstrap",
            "-b",
            help="Number of bootstrap iterations for confidence intervals",
        ),
    ) -> None:
        """Experimental ancestry approximation from DNA data."""
        from pydna_analyzer.ancestry import AncestryAnalyzer

        dataset = load_dataset_with_progress(
            filepath,
            sample=sample,
            include_filtered=include_filtered,
        )
        console.print(f"[green]✓[/] Loaded {dataset.snp_count:,} SNPs from {filepath.name}")
        console.print(
            "[yellow]⚠ Experimental feature:[/] This ancestry module uses a simplified "
            "reference panel and may produce inaccurate results. It is not comparable "
            "to commercial ancestry services."
        )

        with Progress(
            SpinnerColumn(),
            TextColumn("[progress.description]{task.description}"),
            console=console,
            transient=True,
        ) as progress:
            progress.add_task("Estimating ancestry composition...", total=None)
            result = AncestryAnalyzer(n_bootstrap=bootstrap).analyze(dataset)

        coverage_pct = f"{result.coverage * 100:.1f}%"
        console.print(
            f"[green]✓[/] Matched {result.snps_used} / {result.snps_available} "
            f"ancestry markers ({coverage_pct})"
        )

        if result.snps_used == 0:
            console.print(f"\n[yellow]{result.interpretation}[/]")
            raise typer.Exit(0)

        print_ancestry_results(result)

        if output:
            with output.open("w") as f:
                json.dump(serialize_ancestry_result(result), f, indent=2)
            console.print(f"\n[green]✓[/] Results saved to {output}")

    @app.command()
    def serve(
        host: str = typer.Option("127.0.0.1", "--host", help="Host to bind to"),
        port: int = typer.Option(8000, "--port", "-p", help="Port to bind to"),
        reload: bool = typer.Option(False, "--reload", help="Enable auto-reload for development"),
    ) -> None:
        """Start the PyDNA Analyzer REST API server."""
        try:
            import uvicorn
        except ImportError as e:
            console.print("[red]Missing dependency: uvicorn[/]")
            console.print("[dim]Install with: uv sync --extra api[/]")
            raise typer.Exit(1) from e

        try:
            from pydna_analyzer.api import create_app  # noqa: F401
        except ImportError as e:
            console.print("[red]Missing dependency: fastapi[/]")
            console.print("[dim]Install with: uv sync --extra api[/]")
            raise typer.Exit(1) from e

        console.print(f"[bold blue]🧬 PyDNA Analyzer API[/] starting on http://{host}:{port}")
        console.print(f"[dim]API docs: http://{host}:{port}/docs[/]")

        uvicorn.run(
            "pydna_analyzer.api:create_app",
            host=host,
            port=port,
            reload=reload,
            factory=True,
        )
