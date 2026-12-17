from __future__ import annotations

import csv
import os
import queue
import threading
import tkinter as tk
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

from . import APP_NAME, AUTHOR, BUILD_DATE, __version__
from .advanced_analysis_ui import AdvancedAnalysisPanel
from .advanced_ui import AdvancedToolsPanel
from .comparative_ui import ComparativeAnalysisPanel
from .gene_program_validation import normalize_gene_list, validate_gene_programs
from .input_contract import INPUT_SCALES, validate_input_options
from .importers.import_panel import ImportConvertPanel
from .workflow import (
    DEFAULT_C_GENES,
    DEFAULT_S_GENES,
    ScoringOptions,
    SPATIAL_QC_MESSAGE,
    export_result,
    load_scoring_parameters,
    optimize_genes,
    optimize_genes_multiseed,
    run_batch,
    save_multiseed_optimizer_results,
    save_optimizer_results,
    scan_h5ad,
)


APP_ASSET_DIR = Path(__file__).resolve().parent / "assets"
APP_ICON_PNG = APP_ASSET_DIR / "spatialtx_studio_icon.png"
APP_ICON_ICO = APP_ASSET_DIR / "spatialtx_studio_icon.ico"
WINDOWS_APP_USER_MODEL_ID = "SpatialTX.Studio.Desktop"


def _set_windows_app_user_model_id() -> bool:
    """Give the Python-hosted Tk window a stable Windows taskbar identity."""
    if os.name != "nt":
        return False
    try:
        import ctypes

        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(WINDOWS_APP_USER_MODEL_ID)
    except (AttributeError, OSError):
        return False
    return True


class SpatialTXDesktop(tk.Tk):
    def __init__(self) -> None:
        _set_windows_app_user_model_id()
        super().__init__()
        self.title(f"{APP_NAME} v{__version__}")
        self._app_icon_photo: tk.PhotoImage | None = None
        self.app_icon_status = self._apply_application_icon()
        width = min(1680, max(1180, int(self.winfo_screenwidth() * .90)))
        height = min(940, max(760, int(self.winfo_screenheight() * .86)))
        self.geometry(f"{width}x{height}")
        self.minsize(1180, 720)
        self.option_add("*Font", ("Segoe UI", 9))
        self.files: list[Path] = []
        self.last_run: Path | None = None
        self.last_summary = None
        self.pending_genes: dict[str, list[str] | None] = {"C": None, "S": None}
        self.pending_opposite: dict[str, frozenset[str] | None] = {"C": None, "S": None}
        self.advanced_qubo_pool: list[str] | None = None
        self.map_photo = None
        self.map_paths: list[Path] = []
        self.busy = False
        self.messages: queue.Queue[tuple[str, object]] = queue.Queue()
        self._build_style()
        self._build_ui()
        self.after(100, self._poll_messages)

    def _apply_application_icon(self) -> str:
        """Apply packaged icons without making a missing/unsupported icon fatal."""
        applied: list[str] = []
        if os.name == "nt" and APP_ICON_ICO.is_file():
            try:
                self.iconbitmap(default=str(APP_ICON_ICO))
                applied.append("ico")
            except (OSError, tk.TclError):
                pass
        if APP_ICON_PNG.is_file():
            try:
                photo = tk.PhotoImage(master=self, file=str(APP_ICON_PNG))
                self.iconphoto(True, photo)
                self._app_icon_photo = photo
                applied.append("png")
            except (OSError, tk.TclError):
                pass
        return "+".join(applied) if applied else "default"

    def _build_style(self) -> None:
        style = ttk.Style(self)
        if "vista" in style.theme_names():
            style.theme_use("vista")
        style.configure("Title.TLabel", font=("Segoe UI Semibold", 18))
        style.configure("Sub.TLabel", foreground="#4b5563")
        style.configure("Primary.TButton", font=("Segoe UI Semibold", 10))
        style.configure("Treeview", rowheight=24)

    def _build_ui(self) -> None:
        header = ttk.Frame(self, padding=(18, 14, 18, 8))
        header.pack(fill="x")
        ttk.Label(header, text="SpatialTX Studio", style="Title.TLabel").pack(side="left")
        ttk.Button(header, text="Tissue Review · W / 조직 대조", command=self._tissue_review).pack(side="left", padx=8)
        ttk.Label(header, text=f"Desktop v{__version__}  •  h5ad workflow  •  {AUTHOR}", style="Sub.TLabel").pack(side="left", padx=12, pady=(7, 0))
        ttk.Label(header, text="Research use only — not for clinical decisions", foreground="#9a3412").pack(side="right", pady=(7, 0))

        main = ttk.Panedwindow(self, orient="horizontal")
        main.pack(fill="both", expand=True, padx=16, pady=(0, 12))
        left = ttk.Frame(main, padding=2)
        right = ttk.Frame(main, padding=(12, 2, 2, 2))
        main.add(left, weight=2)
        main.add(right, weight=3)

        self.right_tabs = ttk.Notebook(right)
        self.right_tabs.pack(fill="both", expand=True)
        analysis_tab = ttk.Frame(self.right_tabs, padding=10)
        import_tab = ttk.Frame(self.right_tabs, padding=10)
        map_tab = ttk.Frame(self.right_tabs, padding=10)
        qubo_tab = ttk.Frame(self.right_tabs, padding=10)
        theory_tab = ttk.Frame(self.right_tabs, padding=10)
        interpretation_tab = ttk.Frame(self.right_tabs, padding=10)
        about_tab = ttk.Frame(self.right_tabs, padding=10)
        advanced_tab = ttk.Frame(self.right_tabs, padding=10)
        advanced_analysis_tab = ttk.Frame(self.right_tabs, padding=10)
        comparative_tab = ttk.Frame(self.right_tabs, padding=10)
        self.right_tabs.add(analysis_tab, text="Main Mapper")
        self.right_tabs.add(import_tab, text="Import / Convert")
        self.right_tabs.add(map_tab, text="Map Viewer")
        self.right_tabs.add(comparative_tab, text="Comparative Analysis")
        self.right_tabs.add(qubo_tab, text="QUBO Optimizer")
        self.right_tabs.add(theory_tab, text="Theory & Metrics")
        self.right_tabs.add(interpretation_tab, text="Interpretation")
        self.right_tabs.add(advanced_analysis_tab, text="Advanced Analysis")
        self.right_tabs.add(advanced_tab, text="Advanced / Experimental")
        self.right_tabs.add(about_tab, text="About & Version")
        self.interpretation_tab = interpretation_tab
        self.analysis_tab = analysis_tab
        self.comparative_tab = comparative_tab

        source = ttk.LabelFrame(left, text="1  Input and samples", padding=10)
        source.pack(fill="both", expand=True)
        folder_row = ttk.Frame(source)
        folder_row.pack(fill="x")
        self.input_var = tk.StringVar()
        ttk.Entry(folder_row, textvariable=self.input_var).pack(side="left", fill="x", expand=True)
        ttk.Button(folder_row, text="Browse…", command=self._browse_input).pack(side="left", padx=(6, 0))
        ttk.Button(folder_row, text="Scan h5ad", command=self._scan).pack(side="left", padx=(6, 0))

        self.sample_tree = ttk.Treeview(source, columns=("sample", "size", "path"), show="headings", selectmode="extended", height=11)
        self.sample_tree.heading("sample", text="Sample")
        self.sample_tree.heading("size", text="Size")
        self.sample_tree.heading("path", text="Path")
        self.sample_tree.column("sample", width=180, anchor="w")
        self.sample_tree.column("size", width=72, anchor="e")
        self.sample_tree.column("path", width=420, anchor="w")
        sample_scroll = ttk.Scrollbar(source, orient="vertical", command=self.sample_tree.yview)
        self.sample_tree.configure(yscrollcommand=sample_scroll.set)
        self.sample_tree.pack(side="left", fill="both", expand=True, pady=(8, 0))
        sample_scroll.pack(side="right", fill="y", pady=(8, 0))

        sample_actions = ttk.Frame(left, padding=(10, 4, 10, 0))
        sample_actions.pack(fill="x")
        ttk.Button(sample_actions, text="Select all", command=lambda: self.sample_tree.selection_set(self.sample_tree.get_children())).pack(side="left")
        ttk.Button(sample_actions, text="Clear", command=lambda: self.sample_tree.selection_remove(self.sample_tree.selection())).pack(side="left", padx=5)
        self.sample_count = ttk.Label(sample_actions, text="No files scanned", style="Sub.TLabel")
        self.sample_count.pack(side="right")

        programs = ttk.LabelFrame(left, text="2  C/S gene programs", padding=10)
        programs.pack(fill="x", pady=(10, 0))
        gene_grid = ttk.Frame(programs)
        gene_grid.pack(fill="x")
        ttk.Label(gene_grid, text="C-side (immune)").grid(row=0, column=0, sticky="w")
        ttk.Label(gene_grid, text="S-side (stromal)").grid(row=0, column=1, sticky="w", padx=(10, 0))
        self.c_text = tk.Text(gene_grid, height=4, wrap="word", undo=True)
        self.s_text = tk.Text(gene_grid, height=4, wrap="word", undo=True)
        self.c_text.grid(row=1, column=0, sticky="nsew")
        self.s_text.grid(row=1, column=1, sticky="nsew", padx=(10, 0))
        gene_grid.columnconfigure(0, weight=1); gene_grid.columnconfigure(1, weight=1)
        self.c_text.insert("1.0", ", ".join(DEFAULT_C_GENES))
        self.s_text.insert("1.0", ", ".join(DEFAULT_S_GENES))
        self.gene_program_warning = ttk.Label(
            programs,
            text=(
                "C-side and S-side gene programs must be mutually exclusive. "
                "Genes present on both sides are not allowed because they may cancel in R = C - S."
            ),
            foreground="#4b5563",
            wraplength=650,
            justify="left",
        )
        self.gene_program_warning.pack(anchor="w", fill="x", pady=(6, 0))

        settings = ttk.LabelFrame(analysis_tab, text="3  Scoring and output", padding=10)
        settings.pack(fill="x")
        qrow = ttk.Frame(settings); qrow.pack(fill="x")
        self.cq, self.sq, self.gq = tk.StringVar(value="0.80"), tk.StringVar(value="0.80"), tk.StringVar(value="0.60")
        for index, (label, var) in enumerate((("C quantile", self.cq), ("S quantile", self.sq), ("G quantile", self.gq))):
            box = ttk.Frame(qrow); box.grid(row=0, column=index, sticky="ew", padx=(0 if index == 0 else 7, 0))
            ttk.Label(box, text=label).pack(anchor="w")
            ttk.Entry(box, textvariable=var, width=9).pack(fill="x")
            qrow.columnconfigure(index, weight=1)

        robust_box = ttk.LabelFrame(settings, text="Optional robustness and memory diagnostics", padding=8)
        robust_box.pack(fill="x", pady=(9, 0))
        self.smoothing_mode = tk.StringVar(value="none")
        self.normalization_mode = tk.StringVar(value="raw_mean")
        self.smoothing_k = tk.IntVar(value=6)
        self.gaussian_sigma = tk.StringVar(value="0")
        self.perturbation_check = tk.BooleanVar(value=False)
        self.parameter_log_export = tk.BooleanVar(value=True)
        self.loaded_scoring_options = ScoringOptions()
        robust_grid = ttk.Frame(robust_box)
        robust_grid.pack(fill="x")
        ttk.Label(robust_grid, text="Smoothing").grid(row=0, column=0, sticky="w")
        ttk.Combobox(
            robust_grid,
            textvariable=self.smoothing_mode,
            values=("none", "knn_mean", "gaussian"),
            state="readonly",
            width=12,
        ).grid(row=1, column=0, sticky="ew")
        ttk.Label(robust_grid, text="Normalization").grid(row=0, column=1, sticky="w", padx=(7, 0))
        ttk.Combobox(
            robust_grid,
            textvariable=self.normalization_mode,
            values=("raw_mean", "z_score", "rank_quantile"),
            state="readonly",
            width=14,
        ).grid(row=1, column=1, sticky="ew", padx=(7, 0))
        ttk.Label(robust_grid, text="kNN k").grid(row=0, column=2, sticky="w", padx=(7, 0))
        ttk.Spinbox(robust_grid, from_=1, to=50, textvariable=self.smoothing_k, width=7).grid(row=1, column=2, sticky="ew", padx=(7, 0))
        ttk.Label(robust_grid, text="Gaussian sigma").grid(row=0, column=3, sticky="w", padx=(7, 0))
        ttk.Entry(robust_grid, textvariable=self.gaussian_sigma, width=10).grid(row=1, column=3, sticky="ew", padx=(7, 0))
        for column in range(4):
            robust_grid.columnconfigure(column, weight=1)
        check_row = ttk.Frame(robust_box)
        check_row.pack(fill="x", pady=(6, 0))
        ttk.Checkbutton(
            check_row,
            text="Run threshold perturbation check",
            variable=self.perturbation_check,
        ).pack(side="left")
        ttk.Checkbutton(
            check_row,
            text="Export parameter log",
            variable=self.parameter_log_export,
        ).pack(side="left", padx=(12, 0))
        ttk.Button(robust_box, text="Load Main Mapper parameter log...",
                   command=self._load_main_parameters).pack(anchor="w", pady=(5, 0))
        input_section = ttk.Frame(settings)
        input_section.pack(fill="x", pady=(6, 0))
        ttk.Label(input_section, text="Main Mapper input options", foreground="#64748b").pack(anchor="w")
        self.input_options_visible = tk.BooleanVar(value=False)
        ttk.Checkbutton(input_section, text="Advanced input settings (Main Mapper)",
                        variable=self.input_options_visible, command=self._toggle_input_options).pack(anchor="w")
        self.input_summary = ttk.Label(input_section, wraplength=650)
        self.input_summary.pack(anchor="w")
        input_box = ttk.LabelFrame(input_section, text="Input matrix and scale", padding=6)
        self.input_options_frame = input_box
        self.input_source = tk.StringVar(value="X")
        self.input_layer = tk.StringVar(value="")
        self.input_scale = tk.StringVar(value="legacy_auto")
        for variable in (self.input_source, self.input_layer, self.input_scale):
            variable.trace_add("write", self._update_input_summary)
        self._update_input_summary()
        ttk.Label(input_box, text="Source").grid(row=0, column=0, sticky="w")
        self.input_source_widget = ttk.Combobox(input_box, textvariable=self.input_source,
            values=("X", "layer"), state="readonly", width=8)
        self.input_source_widget.grid(row=1, column=0, sticky="w")
        ttk.Label(input_box, text="Exact layer name").grid(row=0, column=1, sticky="w")
        self.input_layer_widget = ttk.Combobox(input_box, textvariable=self.input_layer, width=18)
        self.input_layer_widget.grid(row=1, column=1, padx=6)
        ttk.Label(input_box, text="Declared scale").grid(row=0, column=2, sticky="w")
        self.input_scale_widget = ttk.Combobox(input_box, textvariable=self.input_scale,
            values=tuple(sorted(INPUT_SCALES)), state="readonly", width=15)
        self.input_scale_widget.grid(row=1, column=2)
        ttk.Button(input_box, text="Find shared layers", command=self._refresh_input_layers).grid(row=1, column=3, padx=6)
        ttk.Label(input_box, text="legacy_auto: legacy heuristic | raw_counts: log1p once | log1p / processed: unchanged.\n"
            "Explicit inputs apply only to Main Mapper. Tissue Review reads raw counts from X.\n"
            "Layer must exist in every selected sample; no fallback to X. Scale is a declaration, not automatic verification.",
            foreground="#92400e", wraplength=650).grid(row=2, column=0, columnspan=3, sticky="w")
        ttk.Label(
            robust_box,
            text=(
                "Defaults preserve the existing Main Mapper result. Perturbation stability is a parameter-sensitivity "
                "diagnostic only, not biological validation. Sigma 0 uses an automatic nearest-neighbor scale."
            ),
            style="Sub.TLabel",
            wraplength=650,
        ).pack(anchor="w", fill="x", pady=(5, 0))
        outrow = ttk.Frame(settings); outrow.pack(fill="x", pady=(10, 0))
        self.output_var = tk.StringVar(value=str(Path.cwd() / "desktop_results"))
        ttk.Entry(outrow, textvariable=self.output_var).pack(side="left", fill="x", expand=True)
        ttk.Button(outrow, text="Output…", command=self._browse_output).pack(side="left", padx=(6, 0))
        self.embed_tissue = tk.BooleanVar(value=False)
        ttk.Checkbutton(settings, variable=self.embed_tissue,
                        text="조직 대조 HTML 저장 · Includes tissue image and barcodes in exports").pack(anchor="w", pady=(5, 0))
        ttk.Button(settings, text="Run SpatialTX scoring + maps", style="Primary.TButton", command=self._run).pack(fill="x", pady=(5, 0))
        ttk.Label(
            settings,
            text="Quantiles define relative high-score spots within each sample. See Theory & Metrics before changing defaults.",
            style="Sub.TLabel", wraplength=400,
        ).pack(fill="x", pady=(6, 0))

        results = ttk.LabelFrame(analysis_tab, text="4  Results and export", padding=10)
        results.pack(fill="both", expand=True, pady=(10, 0))
        result_buttons = ttk.Frame(results); result_buttons.pack(fill="x")
        ttk.Button(result_buttons, text="Open results", command=self._open_results).pack(side="left")
        ttk.Button(result_buttons, text="Export folder…", command=lambda: self._export(False)).pack(side="left", padx=5)
        ttk.Button(result_buttons, text="Export zip…", command=lambda: self._export(True)).pack(side="left")
        self.log = tk.Text(results, height=12, state="disabled", wrap="word", background="#f8fafc")
        self.log.pack(fill="both", expand=True, pady=(8, 0))
        self.progress = ttk.Progressbar(results, mode="indeterminate")
        self.progress.pack(fill="x", pady=(7, 0))

        self._build_theory_tab(theory_tab)
        self._build_interpretation_tab(interpretation_tab)
        self._build_about_tab(about_tab)
        self._build_qubo_tab(qubo_tab)
        self._build_map_tab(map_tab)
        self.import_convert_panel = ImportConvertPanel(
            import_tab,
            on_use_in_mapper=self._open_converted_folder,
            on_comparative_manifest=self._open_comparative_manifest,
        )
        self.import_convert_panel.pack(fill="both", expand=True)
        self.comparative_analysis_panel = ComparativeAnalysisPanel(
            comparative_tab,
            get_samples=self._selected,
            get_genes=self._genes,
            get_quantiles=self._quantiles,
            get_scoring_options=self._scoring_options,
            get_output=lambda: self.output_var.get(),
        )
        self.comparative_analysis_panel.pack(fill="both", expand=True)
        self.advanced_analysis_panel = AdvancedAnalysisPanel(
            advanced_analysis_tab,
            get_samples=self._legacy_analysis_samples,
            get_genes=self._genes,
            get_quantiles=self._quantiles,
            get_output=lambda: self.output_var.get(),
        )
        self.advanced_analysis_panel.pack(fill="both", expand=True)
        self.advanced_tools_panel = AdvancedToolsPanel(advanced_tab, on_qubo_pool=self._set_advanced_qubo_pool)
        self.advanced_tools_panel.pack(fill="both", expand=True)

    def _build_qubo_tab(self, parent: ttk.Frame) -> None:
        canvas = tk.Canvas(parent, highlightthickness=0)
        scrollbar = ttk.Scrollbar(parent, orient="vertical", command=canvas.yview)
        content = ttk.Frame(canvas)
        window = canvas.create_window((0, 0), window=content, anchor="nw")
        content.bind("<Configure>", lambda _event: canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.bind("<Configure>", lambda event: canvas.itemconfigure(window, width=event.width))
        canvas.bind("<MouseWheel>", lambda event: canvas.yview_scroll(int(-event.delta / 120), "units"))
        canvas.configure(yscrollcommand=scrollbar.set)
        canvas.pack(side="left", fill="both", expand=True)
        scrollbar.pack(side="right", fill="y")
        parent = content
        ttk.Label(parent, text="C/S gene-program optimizer", font=("Segoe UI Semibold", 13)).pack(anchor="w")
        ttk.Label(
            parent,
            text="Select exactly one h5ad sample on the left. Optimize and apply each side independently, then recompute maps when ready.",
            style="Sub.TLabel", wraplength=440,
        ).pack(anchor="w", pady=(2, 10))

        settings = ttk.LabelFrame(parent, text="1  Optimization settings", padding=10)
        settings.pack(fill="x")
        optrow = ttk.Frame(settings); optrow.pack(fill="x")
        self.k_var, self.pool_var = tk.IntVar(value=8), tk.IntVar(value=40)
        self.iter_var, self.seed_var = tk.IntVar(value=1000), tk.IntVar(value=20260624)
        for index, (label, var) in enumerate((("Genes (k)", self.k_var), ("Pool", self.pool_var), ("Iterations", self.iter_var), ("Seed", self.seed_var))):
            box = ttk.Frame(optrow); box.grid(row=0, column=index, sticky="ew", padx=(0 if index == 0 else 7, 0))
            ttk.Label(box, text=label).pack(anchor="w")
            upper = 99999999 if label == "Seed" else 2000 if label == "Iterations" else 100
            ttk.Spinbox(box, from_=1 if label == "Seed" else 2, to=upper, textvariable=var, width=9).pack(fill="x")
            optrow.columnconfigure(index, weight=1)
        stability_row = ttk.Frame(settings); stability_row.pack(fill="x", pady=(8, 0))
        self.seed_count_var = tk.IntVar(value=10)
        self.consensus_threshold_var = tk.DoubleVar(value=0.80)
        ttk.Label(stability_row, text="Multi-seed runs").grid(row=0, column=0, sticky="w")
        ttk.Spinbox(stability_row, from_=2, to=100, textvariable=self.seed_count_var, width=9).grid(row=1, column=0, sticky="ew", padx=(0, 7))
        ttk.Label(stability_row, text="Consensus threshold").grid(row=0, column=1, sticky="w")
        ttk.Spinbox(stability_row, from_=0.5, to=1.0, increment=0.05, textvariable=self.consensus_threshold_var, width=9).grid(row=1, column=1, sticky="ew")
        stability_row.columnconfigure(0, weight=1); stability_row.columnconfigure(1, weight=1)
        guide = ttk.LabelFrame(settings, text="What do these options mean?", padding=8)
        guide.pack(fill="x", pady=(9, 0))
        ttk.Label(
            guide,
            text=(
                "Genes (k): the fixed number of genes selected for the optimized program. Smaller values are compact and easier to "
                "interpret; larger values retain broader signal but may add redundancy. Default: 8.\n\n"
                "Pool: the maximum number of candidate genes considered. A larger pool broadens the search but can increase runtime "
                "and variability. Default: 40.\n\n"
                "Iterations: simulated-annealing swap attempts. More iterations can improve the search at the cost of runtime. "
                "This does not change k. Default: 1000.\n\n"
                "Seed: fixes the single-run search path. For multi-seed stability it is the first sequential seed. Default: 20260624.\n\n"
                "Multi-seed runs: repeats optimization to measure seed sensitivity. Consensus frequency measures computational stability, not biological validation."
            ),
            wraplength=410, justify="left",
        ).pack(anchor="w", fill="x")
        self.qubo_pool_status = ttk.Label(settings, text="Candidate source: built-in side markers + variable genes", style="Sub.TLabel", wraplength=410)
        self.qubo_pool_status.pack(anchor="w", fill="x", pady=(6, 0))
        method = ttk.LabelFrame(settings, text="How QUBO optimization works", padding=8)
        method.pack(fill="x", pady=(8, 0))
        ttk.Label(
            method,
            text=(
                "1. Build a bounded candidate gene pool.\n"
                "2. Score each gene for C/S alignment, directional R signal, gradient association, spatial enrichment, detection, and variance.\n"
                "3. Penalize overlap with the opposite side, low detection, and highly redundant gene pairs.\n"
                "4. Convert the task into a binary optimization problem that must select exactly k genes.\n"
                "5. Solve it quickly on the local CPU with a classical simulated-annealing heuristic.\n"
                "6. Apply the selected program, then recompute C/S fields and redraw the maps.\n\n"
                "Key idea: QUBO does not simply rank genes one at a time. It selects a complementary gene combination that explains "
                "the C-side or S-side spatial direction while avoiding unnecessary redundancy."
            ),
            wraplength=620, justify="left",
        ).pack(anchor="w", fill="x")

        sides = ttk.Frame(parent)
        sides.pack(fill="both", expand=True, pady=(10, 0))
        sides.columnconfigure(0, weight=1); sides.columnconfigure(1, weight=1)
        for column, side in enumerate(("C", "S")):
            title = "2  C-side (immune)" if side == "C" else "3  S-side (stromal)"
            frame = ttk.LabelFrame(sides, text=title, padding=10)
            frame.grid(row=0, column=column, sticky="nsew", padx=(0, 5) if side == "C" else (5, 0))
            ttk.Button(frame, text=f"Run single-seed QUBO for {side}-side", command=lambda value=side: self._optimize(value, False)).pack(fill="x")
            ttk.Button(frame, text=f"Run multi-seed stability for {side}-side", command=lambda value=side: self._optimize(value, True)).pack(fill="x", pady=(5, 0))
            ttk.Label(frame, text="Selected genes", style="Sub.TLabel").pack(anchor="w", pady=(8, 2))
            selected_text = tk.Text(frame, height=8, wrap="word", state="disabled", background="#f8fafc")
            selected_text.pack(fill="both", expand=True)
            apply_button = ttk.Button(frame, text=f"Apply {side} genes only", command=lambda value=side: self._apply_optimized_side(value), state="disabled")
            apply_button.pack(fill="x", pady=(7, 0))
            ttk.Button(frame, text=f"Restore fixed {side} gene set", command=lambda value=side: self._restore_fixed_side(value)).pack(fill="x", pady=(5, 0))
            status = ttk.Label(frame, text="Not optimized yet.", style="Sub.TLabel", wraplength=190)
            status.pack(fill="x", pady=(5, 0))
            setattr(self, f"qubo_{side.lower()}_text", selected_text)
            setattr(self, f"apply_{side.lower()}_button", apply_button)
            setattr(self, f"qubo_{side.lower()}_status", status)

        finish = ttk.LabelFrame(parent, text="4  Recompute and redraw", padding=10)
        finish.pack(fill="x", pady=(10, 0))
        ttk.Label(
            finish,
            text="Apply C, S, or both above. This final action runs the currently displayed C/S programs on all samples selected at left.",
            style="Sub.TLabel", wraplength=420,
        ).pack(anchor="w")
        ttk.Button(finish, text="Restore both fixed gene sets", command=self._restore_both_fixed).pack(fill="x", pady=(7, 0))
        ttk.Button(finish, text="Recompute scoring + redraw maps", style="Primary.TButton", command=self._recompute_from_qubo).pack(fill="x", pady=(7, 0))

    def _build_about_tab(self, parent: ttk.Frame) -> None:
        ttk.Label(parent, text=APP_NAME, font=("Segoe UI Semibold", 18), foreground="#0f3d56").pack(anchor="w", pady=(8, 0))
        ttk.Label(parent, text=f"Version {__version__}", font=("Segoe UI Semibold", 12)).pack(anchor="w", pady=(2, 14))

        card = ttk.LabelFrame(parent, text="Build information", padding=14)
        card.pack(fill="x")
        details = [
            ("Creator", AUTHOR),
            ("Version", f"v{__version__}"),
            ("Build date", BUILD_DATE),
            ("Edition", "Research preview · Tissue Review and experimental W"),
        ]
        for row, (label, value) in enumerate(details):
            ttk.Label(card, text=label, font=("Segoe UI Semibold", 9)).grid(row=row, column=0, sticky="nw", pady=4)
            ttk.Label(card, text=value, wraplength=310).grid(row=row, column=1, sticky="nw", padx=(14, 0), pady=4)
        card.columnconfigure(1, weight=1)

        description = ttk.LabelFrame(parent, text="Version description", padding=14)
        description.pack(fill="both", expand=True, pady=(12, 0))
        ttk.Label(
            description,
            text=(
                "Use Tissue Review to compare the experimental W ranking with the original balance field. "
                "Main Mapper preserves its original scores and can export an offline tissue overlay. "
                "For exploratory research only.\n\n"
                f"SpatialTX Studio Desktop v{__version__} preserves the original Transition Mapper and adds quantitative Cx/Sx analyses. "
                "It scores immune-side C(x) and stromal-side S(x) gene programs, constructs the balance field "
                "R(x)=C(x)-S(x), estimates its local spatial gradient G(x), and generates exploratory interface and diffuse-transition "
                "calls. Advanced Analysis adds gene composition, interface enrichment, and local spatial interaction outputs without "
                "changing the Cx/Sx definitions. Import / Convert prepares supported Raw 10x MEX/MTX and Raw Visium H5 + spatial "
                "inputs as canonical H5AD before Main Mapper analysis. The desktop edition also retains the fixed-cardinality "
                "QUBO-inspired optimizer.\n\n"
                "Operational regime labels are exploratory candidates and are not validated biological subtypes."
                "\n\nv0.65 preserves the v0.6-beta Comparative Spatial Transition Analysis baseline for pairwise, paired-group, unpaired-group, "
                "and manifest-based sample-level comparisons. It does not perform direct spatial registration or "
                "spot-wise subtraction. The Multi-Pair workflow now displays existing H_expr and V_expr definitions as "
                "optional parallel observational context axes; they do not alter C/S/R, transition masks, or Type A/B/C "
                "candidate labels. Up to six independent pairs retain transparent Good/Caution/Low specimen comparability "
                "QC, QC-aware interpretation, anatomical-site metadata warnings, raw multiaxial exports, and pair-isolated "
                "error handling. The H/V computational and audit validation layer records effective genes, per-sample "
                "coverage/status, raw q90, within-pair pooled high-context fractions, and local high-context fractions. "
                "No combined response score is calculated. The optional Multi-axis Reliability Layer is disabled by default. "
                "It preserves legacy signed Balance and uses a separate pre-z-score nonnegative program abundance for "
                "Activity/Direction/Co-activation, with count-and-fraction validity gates, score-domain diagnostics, strict "
                "cross-exclusivity, gene coverage, and axis-dependence QC. Existing result files, single-sample behavior, and "
                "Single Pair behavior remain unchanged."
                "\n\nv0.68-dev connects B/A/D with existing unsmoothed, non-centered H/V fields in a "
                "sample-specific Context dependence audit. Pearson/Spearman coefficients retain source and "
                "support QC; new context p-values/FDR remain unavailable until a spatial null is calibrated. "
                "This local development build does not resolve all inherited input-scale or statistical limitations."
            ),
            wraplength=430, justify="left",
        ).pack(anchor="nw", fill="x")
        ttk.Label(
            description,
            text="Research use only — not intended for diagnosis, treatment selection, or clinical decision-making.",
            foreground="#9a3412", wraplength=430, justify="left",
        ).pack(anchor="w", pady=(16, 0))

    def _build_map_tab(self, parent: ttk.Frame) -> None:
        toolbar = ttk.Frame(parent)
        toolbar.pack(fill="x")
        ttk.Label(toolbar, text="Spatial map").pack(side="left")
        self.map_sample_var = tk.StringVar()
        self.map_combo = ttk.Combobox(toolbar, textvariable=self.map_sample_var, state="readonly", width=28)
        self.map_combo.pack(side="left", padx=6)
        self.map_combo.bind("<<ComboboxSelected>>", lambda _event: self._display_selected_map())
        self.map_previous_button = ttk.Button(toolbar, text="Previous", command=lambda: self._step_map(-1), state="disabled")
        self.map_previous_button.pack(side="left")
        self.map_next_button = ttk.Button(toolbar, text="Next", command=lambda: self._step_map(1), state="disabled")
        self.map_next_button.pack(side="left", padx=5)
        self.map_fit_button = ttk.Button(toolbar, text="Fit to window", command=self._display_selected_map, state="disabled")
        self.map_fit_button.pack(side="left")
        self.map_external_button = ttk.Button(toolbar, text="Open externally", command=self._open_viewer_map, state="disabled")
        self.map_external_button.pack(side="right")
        self.map_canvas = tk.Canvas(parent, background="#111827", highlightthickness=0)
        self.map_canvas.pack(fill="both", expand=True, pady=(8, 0))
        self.map_canvas.create_text(20, 20, anchor="nw", fill="#cbd5e1", text="Run SpatialTX scoring to view generated maps here.", tags="placeholder")
        self.map_canvas.bind("<Configure>", lambda _event: self.after_idle(self._display_selected_map) if self.map_paths else None)

    def _refresh_map_list(self) -> None:
        self.map_paths = []
        names: list[str] = []
        if self.last_summary is not None:
            for _, row in self.last_summary.iterrows():
                path = Path(str(row.get("spatial_map_png", "")))
                if str(row.get("status", "")) == "ok" and path.is_file():
                    self.map_paths.append(path)
                    names.append(str(row.get("sample", path.stem)))
        self.map_combo.configure(values=names)
        if names:
            self.map_combo.configure(state="readonly")
            for button in (self.map_previous_button, self.map_next_button, self.map_fit_button, self.map_external_button):
                button.configure(state="normal")
            self.map_combo.current(0)
            self._display_selected_map()
        else:
            self.map_sample_var.set("")
            self.map_combo.configure(state="disabled")
            for button in (self.map_previous_button, self.map_next_button, self.map_fit_button, self.map_external_button):
                button.configure(state="disabled")
            self.map_canvas.delete("all")
            self.map_canvas.create_text(
                20, 20, anchor="nw", fill="#cbd5e1",
                text="No spatial map is available. Samples with incomplete spatial QC retain expression-only results.",
            )

    def _display_selected_map(self) -> None:
        if not self.map_paths or not hasattr(self, "map_canvas"):
            return
        from PIL import Image, ImageTk

        index = self.map_combo.current()
        if index < 0 or index >= len(self.map_paths):
            index = 0
        try:
            with Image.open(self.map_paths[index]) as source:
                image = source.convert("RGB")
                width = max(200, self.map_canvas.winfo_width() - 20)
                height = max(200, self.map_canvas.winfo_height() - 20)
                image.thumbnail((width, height), Image.Resampling.LANCZOS)
                self.map_photo = ImageTk.PhotoImage(image)
            self.map_canvas.delete("all")
            self.map_canvas.create_image(self.map_canvas.winfo_width() // 2, self.map_canvas.winfo_height() // 2, image=self.map_photo, anchor="center")
        except Exception as exc:
            self.map_canvas.delete("all")
            self.map_canvas.create_text(20, 20, anchor="nw", fill="#fecaca", text=f"Could not display map:\n{exc}")

    def _step_map(self, direction: int) -> None:
        if not self.map_paths:
            return
        self.map_combo.current((max(0, self.map_combo.current()) + direction) % len(self.map_paths))
        self._display_selected_map()

    def _open_viewer_map(self) -> None:
        index = self.map_combo.current()
        if not self.map_paths or index < 0:
            messagebox.showinfo("Spatial map", "Run scoring first.", parent=self); return
        try:
            os.startfile(self.map_paths[index])
        except OSError as exc:
            messagebox.showerror("Spatial map", str(exc), parent=self)

    def _set_advanced_qubo_pool(self, genes: list[str], source: Path) -> None:
        self.advanced_qubo_pool = list(genes)
        self.pool_var.set(max(len(genes), self.k_var.get()))
        self.qubo_pool_status.configure(text=f"Candidate source: Advanced export ({len(genes)} genes) — {source}")
        self._write_log(f"Loaded {len(genes)} Advanced candidates into the QUBO optimizer.")

    def _build_theory_tab(self, parent: ttk.Frame) -> None:
        toolbar = ttk.Frame(parent)
        toolbar.pack(fill="x")
        ttk.Label(toolbar, text="Interface-centered model", font=("Segoe UI Semibold", 13)).pack(side="left")
        ttk.Button(toolbar, text="Back to analysis", command=lambda: self.right_tabs.select(0)).pack(side="right")

        container = ttk.Frame(parent)
        container.pack(fill="both", expand=True, pady=(8, 0))
        scroll = ttk.Scrollbar(container, orient="vertical")
        theory = tk.Text(
            container, wrap="word", yscrollcommand=scroll.set, relief="flat",
            background="#f8fafc", padx=14, pady=12, spacing1=3, spacing3=7,
        )
        scroll.configure(command=theory.yview)
        theory.pack(side="left", fill="both", expand=True)
        scroll.pack(side="right", fill="y")
        theory.tag_configure("h1", font=("Segoe UI Semibold", 14), foreground="#0f3d56", spacing1=10, spacing3=5)
        theory.tag_configure("h2", font=("Segoe UI Semibold", 11), foreground="#155e75", spacing1=8, spacing3=3)
        theory.tag_configure("formula", font=("Consolas", 10), background="#eaf4f7", lmargin1=12, lmargin2=12, spacing1=5, spacing3=5)
        theory.tag_configure("note", foreground="#7c2d12", background="#fff7ed", lmargin1=8, lmargin2=8)
        sections = [
            ("h1", "What SpatialTX is asking\n"),
            (None, "SpatialTX does not classify a tissue by cell type alone. It asks whether immune-side and stromal-side expression programs form a localized spatial interface, a diffuse transition field, or a relatively flat pattern.\n"),
            ("h2", "1. Core fields\n"),
            ("formula", "C(x) = mean z-scored expression of the C-side gene program\nS(x) = mean z-scored expression of the S-side gene program\nR(x) = C(x) - S(x)\nG(x) = mean |R(x) - R(neighbor)| over six nearest spatial neighbors\n"),
            (None, "C and S are relative program activities within a sample. R is the local balance: positive values favor the C-side program and negative values favor the S-side program. G becomes large where that balance changes sharply in space.\n"),
            ("h2", "2. Interface and diffuse transition calls\n"),
            ("formula", "high_C = C >= sample C quantile\nhigh_S = S >= sample S quantile\nhigh_G = G >= sample G quantile\ninterface = high_C AND high_S AND high_G\ndiffuse = high_G AND (high_C OR high_S) AND NOT interface\n"),
            (None, "The defaults (C=.80, S=.80, G=.60) are sample-relative thresholds. Raising a quantile makes the call more selective; lowering it increases sensitivity and usually increases the number of candidate spots. These are exploratory settings, not universal biological cutoffs.\n"),
            ("h2", "3. Operational regimes\n"),
            (None, "Type_A_candidate: interface fraction is at least 1%; a localized interface-like signal is present.\n\nType_B_candidate: Type A is absent, but diffuse fraction is at least 5%; transition burden is spatially distributed rather than localized.\n\nType_C_candidate: neither condition is met; the sample is transition-poor or comparatively flat under the current gene programs and thresholds.\n"),
            ("h2", "4. Metrics worth reading together\n"),
            (None, "interface_fraction — fraction of spots meeting the interface rule.\ninterface_coherence_score — interface fraction multiplied by the largest connected-component ratio; favors a coherent interface over scattered hits.\ndiffuse_fraction — fraction of diffuse-transition spots.\ntransition_burden_score — combines diffuse fraction, upper-tail gradient strength, and spatial fragmentation.\nR_dynamic_range — separation between the 90th and 10th percentiles of R.\nC/S_gene_coverage — requested program genes actually present in the h5ad feature set. Low coverage weakens interpretation.\nQC_flag — PASS, WARN, or FAIL based on gene coverage, coordinate validity, feature-name uniqueness, C/S overlap, and spot count.\n"),
            ("h2", "5. QUBO-inspired optimizer\n"),
            (None, "The optimizer chooses exactly k genes from a bounded candidate pool. It rewards agreement with the selected side, directional R separation, spatial-gradient alignment, variance, and detection. It penalizes opposite-side correlation, low detection, and redundant gene pairs. A classical simulated-annealing search minimizes the resulting binary objective. It is QUBO-inspired, not a quantum backend. Multi-seed mode reports selection frequency, objective stability, gene-set overlap, R-field agreement, and consensus candidates. QUBO energy is lower-is-better only for otherwise identical problems, and consensus measures computational stability rather than biological validation.\n"),
            ("h1", "Advanced Analysis: rationale and interpretation\n"),
            (None, "Advanced Analysis keeps the same C(x), S(x), R(x), spatial-neighbor graph, and interface rule used by the main workflow. Its three modules describe which requested genes contribute to each program, how their expression differs between interface and non-interface spots, and how the two program fields are organized locally in space.\n"),
            ("h2", "6. Gene Composition\n"),
            ("formula", "gene contribution (%) = 100 x gene weight / sum of weights within C or S\ngene weight = mean transformed expression\n(use mean absolute transformed expression when the processed scale contains negative values)\n"),
            (None, "This is a within-program descriptive decomposition. It helps reveal whether a C-side or S-side score is broadly supported or dominated by a small number of genes. Missing genes remain visible with zero contribution. Percentages are not effect sizes, cell fractions, causal importance, or evidence that a gene defines a biological state.\n"),
            ("h2", "7. Interface Enrichment\n"),
            ("formula", "interface group = high C AND high S AND high G\ncomparison = expression in interface spots versus all other spots\nreported evidence = fold enrichment + Hedges' g + two-sided Mann-Whitney U\nmultiple testing = Benjamini-Hochberg false-discovery-rate adjustment\n"),
            (None, "Fold enrichment describes direction and magnitude on the transformed expression scale. Hedges' g is a standardized mean difference with a small-sample correction. The rank-based Mann-Whitney test is paired with FDR adjustment across the reported genes. Read these quantities together: statistical ranking alone does not establish biological relevance.\n"),
            ("note", "Important dependence caveat\nThe interface is defined partly from the same C/S genes being tested, and nearby spots are spatially autocorrelated. Therefore these p-values are exploratory summaries, not independent confirmatory tests. Validate findings with held-out samples, alternative gene programs, sensitivity analyses, and methods that explicitly model study design and spatial dependence.\n"),
            ("h2", "8. Local C/S Spatial Interaction\n"),
            ("formula", "C_unit, S_unit = sample-wise 5th-to-95th percentile robust scaling\nlocal C/S = mean of each spot and its six nearest spatial neighbors\ncoexistence = mean min(local C, local S)\nantagonism = mean |local C - local S|\nbalance = mean [1 - |local C-local S|/(local C+local S)]\noverlap = sum min(local C,local S) / sum max(local C,local S)\n"),
            (None, "Coexistence and overlap increase when both local program fields are high in the same neighborhoods. Antagonism increases when one local field dominates the other. Edge mixing measures how often neighboring C-dominant and S-dominant regions meet across the spatial graph. These indices summarize spatial organization; they do not demonstrate molecular interaction, signaling, ligand-receptor binding, or causality.\n"),
            ("h2", "9. Spatial permutation reference\n"),
            (None, "The interaction module holds coordinates and the C field fixed, randomly permutes S activation across spots, recomputes neighborhood values, and compares observed indices with that seeded null distribution. The resulting z-scores and two-sided permutation p-values ask whether the observed C/S arrangement differs from random S placement under this specific graph and scaling. They remain conditional on the selected genes, preprocessing, coordinates, neighbor definition, and sample.\n"),
            ("h2", "10. Spatial Graph and Neighborhood Analysis\n"),
            ("formula", "H_expr(x) = hypoxia-associated expression field\nV_expr(x) = endothelial/angiogenic expression proxy\nneighborhood enrichment p = (extreme_count + 1) / (n_permutations + 1)\n"),
            (None, "The v0.4 graph workflow is optional and separate from Main Mapper scoring. It audits input state, distinguishes native-coordinate from calibrated physical radius, builds radius, Visium-lattice, or symmetric-KNN sparse graphs, reports graph/context QC, and separates same-spot overlap, neighboring-spot enrichment, and continuous edge association. H_expr and V_expr do not modify R(x), Type A/B/C labels, Type B internal patterns, or transition masks. V_expr is not vessel density, perfusion, vascularity, or functional blood supply.\n"),
            ("note", "Graph interpretation guardrail\nNeighborhood enrichment, binary-mask association, and continuous edge statistics describe exploratory spatial association under the selected graph and permutation settings. They do not prove causal interaction, signaling, clinical relevance, or treatment response.\n"),
            ("h2", "11. Recommended reading order\n"),
            (None, "First review QC, coordinate source, and C/S gene coverage. Then inspect gene composition for single-gene dominance, compare enrichment magnitude with FDR and effect size, and finally interpret interaction indices against their permutation reference. Repeat with plausible thresholds and gene programs. Cross-sample comparisons require harmonized preprocessing and study-level statistical design.\n"),
            ("note", "Interpretation guardrail\nRegime labels are operational candidates. Gene-program edits and optimization can change the result, so compare baseline and recomputed maps and review gene coverage. SpatialTX Studio is an exploratory research prototype and is not intended for diagnosis or treatment decisions.\n"),
        ]
        for tag, text in sections:
            theory.insert("end", text, tag or ())
        theory.configure(state="disabled")

    def _build_interpretation_tab(self, parent: ttk.Frame) -> None:
        ttk.Label(parent, text="Run interpretation", font=("Segoe UI Semibold", 13)).pack(anchor="w")
        ttk.Label(
            parent,
            text="After scoring, this table links each operational call to the metrics that produced it.",
            style="Sub.TLabel", wraplength=430,
        ).pack(anchor="w", pady=(2, 8))
        columns = ("sample", "regime", "qc", "interface", "coherence", "diffuse", "burden")
        self.result_tree = ttk.Treeview(parent, columns=columns, show="headings", height=8, selectmode="browse")
        headings = {"sample": "Sample", "regime": "Regime", "qc": "QC", "interface": "Interface", "coherence": "Coherence", "diffuse": "Diffuse", "burden": "Burden"}
        widths = {"sample": 120, "regime": 125, "qc": 48, "interface": 68, "coherence": 72, "diffuse": 62, "burden": 62}
        for column in columns:
            self.result_tree.heading(column, text=headings[column])
            self.result_tree.column(column, width=widths[column], anchor="w" if column in {"sample", "regime", "qc"} else "e")
        self.result_tree.pack(fill="x")
        self.result_tree.bind("<<TreeviewSelect>>", self._on_result_selected)
        actions = ttk.Frame(parent)
        actions.pack(fill="x", pady=(6, 0))
        self.open_selected_map_button = ttk.Button(
            actions, text="Open selected map", command=self._open_selected_map, state="disabled"
        )
        self.open_selected_map_button.pack(side="left")
        self.mapper_review_button = ttk.Button(actions, text="조직 대조 열기", command=self._open_mapper_review, state="disabled")
        self.mapper_review_button.pack(side="left", padx=5)
        ttk.Button(actions, text="Open results folder", command=self._open_results).pack(side="left", padx=6)
        self.interpret_text = tk.Text(parent, wrap="word", height=16, state="disabled", background="#f8fafc", padx=10, pady=8)
        self.interpret_text.pack(fill="both", expand=True, pady=(8, 0))
        self._set_interpretation_text("No completed run yet. Run SpatialTX scoring, then return here for sample-level interpretation.")

    def _browse_input(self) -> None:
        folder = filedialog.askdirectory(title="Select folder containing h5ad files")
        if folder:
            self.input_var.set(folder)
            self._scan()

    def _browse_output(self) -> None:
        folder = filedialog.askdirectory(title="Select results folder")
        if folder:
            self.output_var.set(folder)

    def _open_converted_folder(self, folder: Path) -> None:
        """Hand a converted h5ad folder to the unchanged Main Mapper scanner."""
        self.input_var.set(str(Path(folder)))
        self._scan()
        children = self.sample_tree.get_children()
        if children:
            self.sample_tree.selection_set(children)
        self.right_tabs.select(self.analysis_tab)

    def _open_comparative_manifest(self, manifest: Path) -> None:
        """Load a reviewed manifest without automatically running comparative analysis."""
        groups: list[str] = []
        try:
            with Path(manifest).open("r", encoding="utf-8-sig", newline="") as handle:
                for row in csv.DictReader(handle):
                    group = str(row.get("group", "")).strip()
                    if group and group not in groups:
                        groups.append(group)
        except OSError:
            groups = []
        self.comparative_analysis_panel.mode_var.set("manifest_batch")
        self.comparative_analysis_panel.manifest_var.set(str(Path(manifest)))
        if len(groups) >= 2:
            reference = "pre" if "pre" in groups else groups[0]
            target = "post" if "post" in groups and "post" != reference else next(
                group for group in groups if group != reference
            )
            self.comparative_analysis_panel.reference_var.set(reference)
            self.comparative_analysis_panel.target_var.set(target)
        self.comparative_analysis_panel._update_mode_state()
        self.right_tabs.select(self.comparative_tab)

    def _scan(self) -> None:
        try:
            self.files = scan_h5ad(self.input_var.get())
        except Exception as exc:
            messagebox.showerror("Scan failed", str(exc), parent=self)
            return
        self.sample_tree.delete(*self.sample_tree.get_children())
        for index, path in enumerate(self.files):
            size = path.stat().st_size / (1024 * 1024)
            self.sample_tree.insert("", "end", iid=str(index), values=(path.stem, f"{size:.1f} MB", str(path)))
        self.sample_count.configure(text=f"{len(self.files)} h5ad file(s)")
        self._write_log(f"Scanned {len(self.files)} h5ad file(s) in {self.input_var.get()}")

    def _selected(self) -> list[Path]:
        return [self.files[int(item)] for item in self.sample_tree.selection()]

    def _legacy_analysis_samples(self) -> list[Path]:
        options = self._scoring_options()
        if options.input_layer is not None or options.input_scale != "legacy_auto":
            raise ValueError("This analysis is not connected to explicit input settings yet. Use X + legacy_auto, or run Main Mapper.")
        return self._selected()

    def _toggle_input_options(self) -> None:
        if self.input_options_visible.get():
            self.input_options_frame.pack(fill="x", pady=(4, 0))
        else:
            self.input_options_frame.pack_forget()

    def _update_input_summary(self, *_args) -> None:
        source = self.input_source.get()
        scale = self.input_scale.get()
        if source == "X" and scale == "legacy_auto":
            text = "Default input: X / legacy_auto (heuristic)"
            color = "#64748b"
        else:
            matrix = "X" if source == "X" else f"layer: {self.input_layer.get() or '[name required]'}"
            text = f"Custom input active: {matrix} / {scale} — Main Mapper only"
            color = "#92400e"
        self.input_summary.configure(text=text, foreground=color)

    def _refresh_input_layers(self) -> None:
        if self.busy:
            return
        try:
            import h5py
            selected = self._selected()
            if not selected:
                raise ValueError("Select samples on the left first.")
            common = None
            for path in selected:
                with h5py.File(path, "r") as handle:
                    names = set(handle["layers"].keys()) if "layers" in handle else set()
                common = names if common is None else common & names
            self.input_layer_widget.configure(values=tuple(sorted(common)))
            if not common:
                messagebox.showinfo("Input layers", "No shared layers found. X remains available; no settings were changed.", parent=self)
        except Exception as exc:
            messagebox.showwarning("Cannot inspect layers", str(exc), parent=self)

    def _genes(self) -> tuple[list[str], list[str]]:
        try:
            validation = validate_gene_programs(
                self.c_text.get("1.0", "end"),
                self.s_text.get("1.0", "end"),
                mode="custom",
            )
        except Exception as exc:
            if hasattr(self, "gene_program_warning"):
                self.gene_program_warning.configure(text=str(exc), foreground="#b91c1c")
            raise
        self.current_gene_validation = validation
        if hasattr(self, "gene_program_warning"):
            if validation.warnings:
                self.gene_program_warning.configure(
                    text=" ".join(validation.warnings),
                    foreground="#9a3412",
                )
            else:
                self.gene_program_warning.configure(
                    text=(
                        "C-side and S-side gene programs must be mutually exclusive. "
                        "Genes present on both sides are not allowed because they may cancel in R = C - S."
                    ),
                    foreground="#4b5563",
                )
        return validation.normalized_c_genes, validation.normalized_s_genes

    def _quantiles(self) -> tuple[float, float, float]:
        values = tuple(float(v.get()) for v in (self.cq, self.sq, self.gq))
        if any(v <= 0 or v >= 1 for v in values):
            raise ValueError("C, S and G quantiles must be between 0 and 1.")
        return values

    def _load_main_parameters(self) -> None:
        if self.busy:
            messagebox.showinfo("SpatialTX is busy", "Wait for the current job to finish.", parent=self)
            return
        path = filedialog.askopenfilename(parent=self, title="Load Main Mapper parameter log",
                                          filetypes=[("Parameter JSON", "*.json")])
        if not path:
            return
        try:
            preset = load_scoring_parameters(path)
        except Exception as exc:
            messagebox.showwarning("Cannot load parameters", str(exc), parent=self)
            return
        options = preset["options"]
        for widget, key in ((self.c_text, "c_genes"), (self.s_text, "s_genes")):
            widget.delete("1.0", "end")
            widget.insert("1.0", ", ".join(preset[key]))
        for variable, key in ((self.cq, "c_q"), (self.sq, "s_q"), (self.gq, "g_q")):
            variable.set(str(preset[key]))
        for name in ("smoothing_mode", "normalization_mode", "smoothing_k", "gaussian_sigma",
                     "perturbation_check", "parameter_log_export"):
            getattr(self, name).set(getattr(options, name))
        self.loaded_scoring_options = options
        self.input_source.set("X" if options.input_layer is None else "layer")
        self.input_layer.set(options.input_layer or "")
        self.input_scale.set(options.input_scale)
        self._invalidate_stale_qubo_candidates()
        self._write_log(f"Loaded Main Mapper settings from {path}. Input/output paths and QUBO/context settings were not restored; no analysis was run.")

    def _scoring_options(self) -> ScoringOptions:
        layer = self.input_layer.get() if self.input_source.get() == "layer" else None
        scale = self.input_scale.get()
        validate_input_options(layer, scale)
        sigma = float(self.gaussian_sigma.get().strip() or "0")
        if sigma < 0:
            raise ValueError("Gaussian sigma must be zero or positive.")
        smoothing_k = int(self.smoothing_k.get())
        if smoothing_k < 1:
            raise ValueError("Smoothing k must be at least 1.")
        return ScoringOptions(
            smoothing_mode=self.smoothing_mode.get(),
            smoothing_k=smoothing_k,
            gaussian_sigma=sigma,
            normalization_mode=self.normalization_mode.get(),
            perturbation_check=bool(self.perturbation_check.get()),
            parameter_log_export=bool(self.parameter_log_export.get()),
            c_q_list=self.loaded_scoring_options.c_q_list,
            s_q_list=self.loaded_scoring_options.s_q_list,
            g_q_list=self.loaded_scoring_options.g_q_list,
            dense_warning_gb=self.loaded_scoring_options.dense_warning_gb,
            input_layer=layer,
            input_scale=scale,
        )

    def _background(self, function) -> None:
        self.busy = True
        self.progress.start(12)
        self._set_controls(False)
        threading.Thread(target=function, daemon=True).start()

    def _set_controls(self, enabled: bool) -> None:
        # Keep the UI readable while a data job is active; command handlers also validate state.
        self.config(cursor="" if enabled else "watch")

    def _tissue_review(self) -> None:
        if self.busy:
            return
        window = tk.Toplevel(self)
        window.title(f"Tissue Review • {__version__}")
        box = ttk.Frame(window, padding=18)
        box.pack(fill="both", expand=True)
        ttk.Label(box, text="조직 대조  /  Tissue Review", style="Title.TLabel").pack(anchor="w")
        ttk.Label(box, text="Experimental W · Compare weighted boundaries with the original R ranking.\n"
                  "단일 절편 H5AD · X 원시 카운트 전용 · Main Mapper 사용자 설정과 별도 실행\n"
                  "기본 C/S 패널, 격자 직접 이웃, 1만 카운트 환산 후 log1p를 사용합니다.\n"
                  "조직 영상이 없으면 좌표만 표시합니다. 연구용이며 병리 판독을 대신하지 않습니다.").pack(anchor="w", pady=8)
        samples = self._selected()
        path = tk.StringVar(value=str(samples[0]) if len(samples)==1 else "")
        output = tk.StringVar(value=self.output_var.get())
        def choose():
            f=filedialog.askopenfilename(parent=window,filetypes=[("H5AD","*.h5ad")])
            if f:
                path.set(f)
        def destination():
            f=filedialog.askdirectory(parent=window)
            if f:
                output.set(f)
        for label,var,cmd in [("H5AD…",path,choose),("저장 위치…",output,destination)]:
            row=ttk.Frame(box)
            row.pack(fill="x",pady=3)
            ttk.Entry(row,textvariable=var,width=55).pack(side="left",fill="x",expand=True)
            ttk.Button(row,text=label,command=cmd).pack(side="right")
        platform=tk.StringVar(value="visium")
        epi=tk.BooleanVar()
        ref=tk.BooleanVar()
        for v,label in [("visium","Visium 표준 육각 격자 (HD 제외)"),("square","정사각 격자 (HER2ST 등)")]:
            ttk.Radiobutton(box,variable=platform,value=v,text=label).pack(anchor="w")
        ttk.Checkbutton(box,text="상피·기질 대조 점수 추가 (상피 조직용)",variable=epi).pack(anchor="w")
        ttk.Checkbutton(box,text="HER2ST 연구 모델 추가 (유방암 정사각 격자 전용 · 탐색적)",variable=ref).pack(anchor="w")
        def start():
            if self.busy:
                return
            args=(path.get(),output.get(),platform.get(),epi.get() or ref.get(),ref.get())
            if not Path(args[0]).is_file() or not args[1].strip() or (args[4] and args[2]!="square"):
                messagebox.showerror("Tissue Review","입력·저장 위치와 격자 종류를 확인하세요.",parent=window)
                return
            def work():
                try:
                    from .tissue_cli import run
                    self.messages.put(("tissue_done",run(*args)))
                except Exception as exc:
                    self.messages.put(("error",("Tissue Review",exc)))
            window.destroy()
            self._background(work)
        ttk.Button(box,text="실행하고 대조 화면 열기",command=start).pack(fill="x",pady=10)

    def _run(self) -> None:
        if self.busy:
            messagebox.showinfo("SpatialTX is busy", "Wait for the current job to finish.", parent=self); return
        try:
            selected, (c, s), quantiles = self._selected(), self._genes(), self._quantiles()
            scoring_options = self._scoring_options()
            embed = self.embed_tissue.get()
            if not selected:
                raise ValueError("Select at least one sample in the scan table.")
            output = self.output_var.get().strip()
            if not output:
                raise ValueError("Choose an output folder.")
        except Exception as exc:
            messagebox.showwarning("Cannot run", str(exc), parent=self); return

        def work():
            try:
                run_dir, summary = run_batch(
                    selected,
                    output,
                    c,
                    s,
                    lambda m: self.messages.put(("log", m)),
                    *quantiles,
                    options=scoring_options,
                    embed_tissue=embed,
                )
                self.messages.put(("run_done", (run_dir, summary)))
            except Exception as exc:
                self.messages.put(("error", ("SpatialTX run failed", exc)))
        self._background(work)

    def _optimize(self, side: str, multi_seed: bool = False) -> None:
        if self.busy:
            messagebox.showinfo("SpatialTX is busy", "Wait for the current job to finish.", parent=self); return
        try:
            selected, (c, s) = self._legacy_analysis_samples(), self._genes()
            if len(selected) != 1:
                raise ValueError("Select exactly one sample for gene optimization.")
            k, pool, iterations, seed = self.k_var.get(), self.pool_var.get(), self.iter_var.get(), self.seed_var.get()
            if k > pool:
                raise ValueError("Selected gene count (k) cannot exceed candidate pool size.")
            seed_count = self.seed_count_var.get()
            consensus_threshold = self.consensus_threshold_var.get()
            if multi_seed and seed_count < 2:
                raise ValueError("Multi-seed optimization requires at least two seeds.")
            if not 0 < consensus_threshold <= 1:
                raise ValueError("Consensus threshold must be greater than 0 and at most 1.")
        except Exception as exc:
            messagebox.showwarning("Cannot optimize", str(exc), parent=self); return
        mode = f"multi-seed stability ({seed_count} seeds)" if multi_seed else "single-seed"
        opposite_snapshot = frozenset(s if side == "C" else c)
        self._write_log(f"Optimizing {side}-side genes for {selected[0].name}: {mode}…")

        def work():
            try:
                root = self.last_run or Path(self.output_var.get())
                if multi_seed:
                    genes, runs, frequency, overlap, details, summary = optimize_genes_multiseed(
                        selected[0], side, c, s, k, pool, iterations,
                        candidate_genes=self.advanced_qubo_pool,
                        seed_start=seed,
                        seed_count=seed_count,
                        consensus_threshold=consensus_threshold,
                        progress=lambda message: self.messages.put(("log", message)),
                    )
                    saved = save_multiseed_optimizer_results(
                        root, selected[0].stem, side, runs, frequency, overlap, details, summary
                    )
                    self.messages.put(("optimizer_multiseed_done", (side, genes, summary, saved, opposite_snapshot)))
                else:
                    genes, detail, summary = optimize_genes(
                        selected[0], side, c, s, k, pool, iterations,
                        candidate_genes=self.advanced_qubo_pool, seed=seed,
                    )
                    saved = save_optimizer_results(root, selected[0].stem, side, detail, summary)
                    self.messages.put(("optimizer_done", (side, genes, summary, saved, opposite_snapshot)))
            except Exception as exc:
                self.messages.put(("error", ("Optimizer failed", exc)))
        self._background(work)

    def _invalidate_stale_qubo_candidates(self) -> set[str]:
        """Never apply a result against a different opposite-side program."""
        invalidated = set()
        for side, widget in (("C", self.s_text), ("S", self.c_text)):
            if not self.pending_genes.get(side):
                continue
            current = frozenset(normalize_gene_list(widget.get("1.0", "end")))
            if self.pending_opposite.get(side) == current:
                continue
            self.pending_genes[side] = None
            self.pending_opposite[side] = None
            button = self.apply_c_button if side == "C" else self.apply_s_button
            status = self.qubo_c_status if side == "C" else self.qubo_s_status
            button.configure(state="disabled")
            opposite = "S" if side == "C" else "C"
            message = (f"{opposite}-side genes changed. Previous {side} candidate is outdated; "
                       f"rerun the {side}-side optimizer before applying. "
                       "Optimizing only one side is supported.")
            status.configure(text=message)
            self._write_log(message)
            invalidated.add(side)
        return invalidated

    def _apply_optimized_side(self, side: str) -> None:
        if side in self._invalidate_stale_qubo_candidates():
            messagebox.showwarning(
                "QUBO candidate needs rerun",
                f"The opposite-side genes changed since this candidate was calculated.\n"
                f"Rerun the {side}-side optimizer, then apply its new result.\n"
                "You may keep the opposite side fixed; optimizing both sides is not required.",
                parent=self,
            )
            return
        genes = self.pending_genes.get(side)
        if not genes:
            messagebox.showinfo("QUBO optimizer", f"Run the {side}-side optimizer first.", parent=self); return
        current_c = self.c_text.get("1.0", "end")
        current_s = self.s_text.get("1.0", "end")
        proposed_c = genes if side == "C" else current_c
        proposed_s = genes if side == "S" else current_s
        try:
            validate_gene_programs(proposed_c, proposed_s, mode="qubo")
        except Exception as exc:
            if hasattr(self, "gene_program_warning"):
                self.gene_program_warning.configure(text=str(exc), foreground="#b91c1c")
            messagebox.showwarning("QUBO optimizer", str(exc), parent=self)
            return
        target = self.c_text if side == "C" else self.s_text
        target.delete("1.0", "end"); target.insert("1.0", ", ".join(genes))
        status = self.qubo_c_status if side == "C" else self.qubo_s_status
        status.configure(text=f"Applied to the {side} gene box. Maps have not been recomputed yet.")
        self._write_log(f"Applied optimized {side}-side program only: {', '.join(genes)}")
        self._invalidate_stale_qubo_candidates()

    def _restore_fixed_side(self, side: str) -> None:
        genes = DEFAULT_C_GENES if side == "C" else DEFAULT_S_GENES
        target = self.c_text if side == "C" else self.s_text
        target.delete("1.0", "end")
        target.insert("1.0", ", ".join(genes))
        self.pending_genes[side] = None
        self.pending_opposite[side] = None
        text_widget = self.qubo_c_text if side == "C" else self.qubo_s_text
        apply_button = self.apply_c_button if side == "C" else self.apply_s_button
        status = self.qubo_c_status if side == "C" else self.qubo_s_status
        text_widget.configure(state="normal")
        text_widget.delete("1.0", "end")
        text_widget.insert("1.0", "Fixed set restored:\n" + "\n".join(genes))
        text_widget.configure(state="disabled")
        apply_button.configure(state="disabled")
        status.configure(text=f"Fixed {side} program restored. Recompute maps when ready.")
        self._write_log(f"Restored fixed {side}-side gene program: {', '.join(genes)}")
        self._invalidate_stale_qubo_candidates()

    def _restore_both_fixed(self) -> None:
        self._restore_fixed_side("C")
        self._restore_fixed_side("S")
        self._write_log("Both fixed C/S gene programs are restored. Use recompute/redraw to generate fixed-set results.")

    def _recompute_from_qubo(self) -> None:
        self._write_log("Recomputing and redrawing with the currently applied C/S gene programs.")
        self._run()

    @staticmethod
    def _number(row, key: str, default: float = 0.0) -> float:
        try:
            value = float(row.get(key, default))
            return value if value == value else default
        except (TypeError, ValueError):
            return default

    def _render_interpretation(self, summary) -> None:
        self.result_tree.delete(*self.result_tree.get_children())
        for index, row in summary.reset_index(drop=True).iterrows():
            status = str(row.get("status", ""))
            if status != "ok":
                values = (row.get("sample", ""), "ERROR", "FAIL", "-", "-", "-", "-")
            elif str(row.get("spatial_qc_status", "PASS")) != "PASS":
                values = (
                    row.get("sample", ""), "Spatial_QC_incomplete", row.get("QC_flag", "WARN"),
                    "-", "-", "-", "-",
                )
            else:
                values = (
                    row.get("sample", ""), row.get("regime_label", ""), row.get("QC_flag", ""),
                    f"{self._number(row, 'interface_fraction'):.3f}",
                    f"{self._number(row, 'interface_coherence_score'):.3f}",
                    f"{self._number(row, 'diffuse_fraction'):.3f}",
                    f"{self._number(row, 'transition_burden_score'):.3f}",
                )
            self.result_tree.insert("", "end", iid=str(index), values=values)
        children = self.result_tree.get_children()
        if children:
            self.result_tree.selection_set(children[0])
            self.result_tree.focus(children[0])
            self._show_interpretation_row(0)

    def _on_result_selected(self, _event=None) -> None:
        selection = self.result_tree.selection()
        if selection:
            self._show_interpretation_row(int(selection[0]))

    def _open_mapper_review(self) -> None:
        import webbrowser
        selection = self.result_tree.selection()
        if not selection or self.last_summary is None:
            return
        path = Path(str(self.last_summary.iloc[int(selection[0])].get("mapper_review_html", "")))
        try:
            if not path.is_file() or not webbrowser.open(path.resolve().as_uri()):
                messagebox.showinfo("조직 대조", str(path), parent=self)
        except OSError as exc:
            messagebox.showerror("조직 대조", str(exc), parent=self)

    def _show_interpretation_row(self, index: int) -> None:
        if self.last_summary is None or index >= len(self.last_summary):
            return
        row = self.last_summary.reset_index(drop=True).iloc[index]
        can_review = Path(str(row.get("mapper_review_html", ""))).is_file()
        self.mapper_review_button.configure(state="normal" if can_review else "disabled")
        status = str(row.get("status", ""))
        if status != "ok":
            self.open_selected_map_button.configure(state="disabled")
            self._set_interpretation_text(
                f"{row.get('sample', 'Sample')} could not be interpreted because scoring failed.\n\n{status}\n\n"
                "Review the run log, gene presence, and spatial coordinates in the input h5ad."
            )
            return
        spatial_qc_status = str(row.get("spatial_qc_status", "PASS"))
        if spatial_qc_status != "PASS":
            self.open_selected_map_button.configure(state="disabled")
            c_cov = self._number(row, "C_gene_coverage")
            s_cov = self._number(row, "S_gene_coverage")
            self._set_interpretation_text(
                f"{row.get('sample', 'Sample')} — Spatial_QC_incomplete\n\n"
                "Expression-only results\n"
                "-----------------------\n"
                "Expression scoring completed.\n"
                f"C/S gene coverage: {c_cov:.0%} / {s_cov:.0%}\n"
                f"R dynamic range: {self._number(row, 'R_dynamic_range'):.3f}\n\n"
                "Spatial results\n"
                "---------------\n"
                f"Spatial QC: {spatial_qc_status}\n"
                f"{SPATIAL_QC_MESSAGE}\n\n"
                "No Type A/B/C spatial regime, localized interface-like candidates, transition metrics, or spatial map were generated."
            )
            return
        map_path = Path(str(row.get("spatial_map_png", "")))
        self.open_selected_map_button.configure(state="normal" if map_path.is_file() else "disabled")
        regime = str(row.get("regime_label", "Unclassified"))
        regime_text = {
            "Type_A_candidate": (
                "A localized interface-like candidate was detected. High C, high S, and high local balance-gradient spots "
                "co-occur above the current sample-relative thresholds. Inspect whether these spots form a plausible tissue boundary."
            ),
            "Type_B_candidate": (
                "A localized interface was not prominent, but diffuse transition burden was detected. The balance field changes across "
                "multiple regions rather than concentrating into one interface."
            ),
            "Type_C_candidate": (
                "The sample is transition-poor or comparatively flat under the current C/S programs and thresholds. This does not prove "
                "biological absence; low feature coverage or unsuitable programs can produce the same operational call."
            ),
        }.get(regime, "No standard operational regime was assigned.")
        interface = self._number(row, "interface_fraction")
        coherence = self._number(row, "interface_coherence_score")
        diffuse = self._number(row, "diffuse_fraction")
        burden = self._number(row, "transition_burden_score")
        dynamic = self._number(row, "R_dynamic_range")
        c_cov = self._number(row, "C_gene_coverage")
        s_cov = self._number(row, "S_gene_coverage")
        coverage_note = "Gene-program coverage is adequate for a first-pass read."
        if min(c_cov, s_cov) < .5:
            coverage_note = "CAUTION: at least one program has <50% feature coverage. Treat the biological interpretation as weak."
        elif min(c_cov, s_cov) < .8:
            coverage_note = "Some requested genes are missing. Compare results after reviewing the detected feature names."
        pattern = str(row.get("public_transition_pattern", "") or "")
        pattern_line = f"\nDiffuse pattern: {pattern}" if pattern and pattern.lower() != "nan" else ""
        qc_flag = str(row.get("QC_flag", "PASS"))
        qc_notes = str(row.get("QC_notes", "") or "")
        qc_line = f"• QC: {qc_flag}" + (f" ({qc_notes})" if qc_notes and qc_notes.lower() != "nan" else "")
        from .mapper_review import summary as tissue_summary
        text = (
            f"{row.get('sample', 'Sample')} — {regime}\n\n{tissue_summary(row)}\n\n{regime_text}\n{pattern_line}\n\n"
            "Key measurements\n"
            f"• Interface fraction: {interface:.3f}\n"
            f"• Interface coherence: {coherence:.3f}\n"
            f"• Diffuse fraction: {diffuse:.3f}\n"
            f"• Transition burden: {burden:.3f}\n"
            f"• R dynamic range: {dynamic:.3f}\n"
            f"• C/S gene coverage: {c_cov:.0%} / {s_cov:.0%}\n\n"
            f"{qc_line}\n\n"
            f"{coverage_note}\n\n"
            "Suggested review\n"
            "1. Open the six-panel map and compare C(x), S(x), R(x), and G(x).\n"
            "2. Check whether candidate spots follow tissue morphology rather than isolated noise.\n"
            "3. Review missing program genes before changing thresholds.\n"
            "4. If using optimized genes, compare baseline and recomputed maps; do not interpret optimization as validation.\n\n"
            "Operational exploratory result — not a clinical classification."
        )
        self._set_interpretation_text(text)

    def _set_interpretation_text(self, text: str) -> None:
        self.interpret_text.configure(state="normal")
        self.interpret_text.delete("1.0", "end")
        self.interpret_text.insert("1.0", text)
        self.interpret_text.configure(state="disabled")

    def _open_selected_map(self) -> None:
        selection = self.result_tree.selection()
        if not selection or self.last_summary is None:
            messagebox.showinfo("Spatial map", "Select a completed sample first.", parent=self); return
        row = self.last_summary.reset_index(drop=True).iloc[int(selection[0])]
        if str(row.get("spatial_qc_status", "PASS")) != "PASS":
            messagebox.showwarning("Spatial map unavailable", SPATIAL_QC_MESSAGE, parent=self)
            return
        path = Path(str(row.get("spatial_map_png", "")))
        if not path.is_file():
            messagebox.showerror("Spatial map", f"Map file was not found:\n{path}", parent=self); return
        try:
            os.startfile(path)
        except OSError as exc:
            messagebox.showerror("Spatial map", str(exc), parent=self)

    def _open_results(self) -> None:
        if not self.last_run:
            messagebox.showinfo("Results", "Run scoring first.", parent=self); return
        try:
            os.startfile(self.last_run)
        except OSError as exc:
            messagebox.showerror("Results", str(exc), parent=self)

    def _export(self, as_zip: bool) -> None:
        if not self.last_run:
            messagebox.showinfo("Export", "Run scoring first.", parent=self); return
        destination = (filedialog.asksaveasfilename(title="Export results zip", defaultextension=".zip", filetypes=[("ZIP archive", "*.zip")])
                       if as_zip else filedialog.askdirectory(title="Export results folder into…"))
        if not destination:
            return
        try:
            exported = export_result(self.last_run, destination, as_zip)
            self._write_log(f"Exported: {exported}")
            messagebox.showinfo("Export complete", str(exported), parent=self)
        except Exception as exc:
            messagebox.showerror("Export failed", str(exc), parent=self)

    def _poll_messages(self) -> None:
        try:
            while True:
                kind, payload = self.messages.get_nowait()
                if kind == "log":
                    self._write_log(str(payload))
                elif kind == "tissue_done":
                    import webbrowser
                    self.progress.stop(); self.busy = False; self._set_controls(True)
                    self._write_log(f"Tissue Review saved: {payload}")
                    try:
                        if not webbrowser.open(payload.resolve().as_uri()):
                            messagebox.showinfo("Tissue Review",str(payload),parent=self)
                    except OSError:
                        messagebox.showinfo("Tissue Review",str(payload),parent=self)
                elif kind == "run_done":
                    self.last_run, summary = payload
                    self.last_summary = summary
                    self._render_interpretation(summary)
                    self._refresh_map_list()
                    ok = int((summary["status"] == "ok").sum()) if "status" in summary else 0
                    self._write_log(f"Run finished: {ok}/{len(summary)} successful\n{self.last_run}")
                    self.progress.stop(); self.busy = False; self._set_controls(True)
                    self.right_tabs.select(self.interpretation_tab)
                    messagebox.showinfo("SpatialTX complete", f"Results saved to:\n{self.last_run}", parent=self)
                elif kind == "optimizer_done":
                    side, genes, summary, saved, opposite_snapshot = payload
                    self.pending_genes[side] = genes
                    self.pending_opposite[side] = opposite_snapshot
                    text_widget = self.qubo_c_text if side == "C" else self.qubo_s_text
                    apply_button = self.apply_c_button if side == "C" else self.apply_s_button
                    status = self.qubo_c_status if side == "C" else self.qubo_s_status
                    text_widget.configure(state="normal")
                    text_widget.delete("1.0", "end")
                    text_widget.insert("1.0", "\n".join(genes))
                    text_widget.configure(state="disabled")
                    apply_button.configure(state="normal")
                    status.configure(text=f"{len(genes)} genes selected. Review, then apply this side.")
                    self._write_log(f"Optimizer selected {len(genes)} {side}-side genes. Details: {saved}")
                    self.progress.stop(); self.busy = False; self._set_controls(True)
                elif kind == "optimizer_multiseed_done":
                    side, genes, summary, saved, opposite_snapshot = payload
                    self.pending_genes[side] = genes
                    self.pending_opposite[side] = opposite_snapshot
                    text_widget = self.qubo_c_text if side == "C" else self.qubo_s_text
                    apply_button = self.apply_c_button if side == "C" else self.apply_s_button
                    status = self.qubo_c_status if side == "C" else self.qubo_s_status
                    core = summary.get("consensus_core_genes", [])
                    text_widget.configure(state="normal")
                    text_widget.delete("1.0", "end")
                    text_widget.insert(
                        "1.0",
                        "Consensus k-set:\n" + "\n".join(genes)
                        + "\n\nCore genes (frequency threshold):\n"
                        + ("\n".join(core) if core else "None at the selected threshold")
                        + f"\n\nStability: {summary.get('stability_label', '')}"
                        + f"\nMedian changed genes: {summary.get('median_pairwise_changed_gene_count', '')}"
                        + f"\nMean R-field correlation: {summary.get('mean_pairwise_R_field_correlation', float('nan')):.3f}"
                        + "\nQUBO energy: lower is better",
                    )
                    text_widget.configure(state="disabled")
                    apply_button.configure(state="normal")
                    status.configure(text=f"Multi-seed consensus selected {len(genes)} genes. Review before applying.")
                    self._write_log(
                        f"Multi-seed optimizer completed for {side}-side: {summary.get('stability_label')}. "
                        f"Consensus details: {saved}"
                    )
                    self.progress.stop(); self.busy = False; self._set_controls(True)
                elif kind == "error":
                    title, exc = payload
                    self._write_log(f"ERROR: {exc}")
                    self.progress.stop(); self.busy = False; self._set_controls(True)
                    messagebox.showerror(title, str(exc), parent=self)
        except queue.Empty:
            pass
        self._invalidate_stale_qubo_candidates()
        self.after(100, self._poll_messages)

    def _write_log(self, message: str) -> None:
        self.log.configure(state="normal")
        self.log.insert("end", str(message).rstrip() + "\n")
        self.log.see("end")
        self.log.configure(state="disabled")


def main() -> None:
    app = SpatialTXDesktop()
    app.mainloop()


if __name__ == "__main__":
    main()
