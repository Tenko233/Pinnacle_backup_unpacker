# -*- coding: utf-8 -*-
"""
Pinnacle backup -> DICOM export tool (Tkinter desktop GUI).

Features:
  1. Select multiple Pinnacle backup .tar files;
  2. Scan and list all patients and their plans;
  3. Check the plans to export (patient checkbox = select/deselect all);
  4. Export the selected plans as RTPLAN / RTDOSE / RTSTRUCT / CT.
"""

import os
import queue
import sys
import tempfile
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import pinnacle_core as core


def _resource_path(rel_path):
    """Resolve a bundled asset in both source runs and PyInstaller onefile builds."""
    base = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(base, rel_path)


def _set_window_icon(root):
    """Set the Tk window title-bar / taskbar icon (separate from the EXE icon)."""
    ico = _resource_path(os.path.join("assets", "app_icon.ico"))
    png = _resource_path(os.path.join("assets", "app_icon.png"))
    try:
        if os.path.exists(png):
            photo = tk.PhotoImage(file=png)
            root.iconphoto(True, photo)
            root._app_icon_photo = photo  # keep reference alive
    except tk.TclError:
        pass
    try:
        if os.path.exists(ico):
            root.iconbitmap(ico)
    except tk.TclError:
        pass


class PinnacleApp:
    def __init__(self, root):
        self.root = root
        root.title("Pinnacle Backup → DICOM Export Tool")
        _set_window_icon(root)
        root.geometry("960x700")

        self.tar_files = []
        self.patients = []
        self.msg_queue = queue.Queue()
        self._tooltip = None
        self._tooltip_label = None
        self._tar_popdown_path = None

        self._build_ui()
        self._setup_tar_tooltip()
        self.root.after(100, self._drain_queue)

    # ---- UI -----------------------------------------------------------------
    def _build_ui(self):
        bar = ttk.Frame(self.root, padding=8)
        bar.pack(fill="x")
        ttk.Button(bar, text="Select .tar files", command=self.choose_tars).pack(side="left")
        self.tar_combo = ttk.Combobox(bar, state="readonly", width=28)
        self.tar_combo.pack(side="left", padx=8)
        self.tar_combo.bind("<<ComboboxSelected>>", self._on_tar_select)
        self._update_tar_combo()
        ttk.Button(bar, text="Scan", command=self.scan).pack(side="left", padx=4)
        ttk.Button(bar, text="Select All", command=lambda: self._set_all(True)).pack(side="left", padx=2)
        ttk.Button(bar, text="Deselect All", command=lambda: self._set_all(False)).pack(side="left", padx=2)

        tree_frame = ttk.Frame(self.root)
        tree_frame.pack(fill="both", expand=True, padx=8, pady=4)
        self.tree = ttk.Treeview(tree_frame, columns=("check", "label"), show="tree headings")
        self.tree.heading("#0", text="Expand")
        self.tree.heading("check", text="Export")
        self.tree.heading("label", text="Patient / Plan")
        self.tree.column("#0", width=55, stretch=False, anchor="center")
        self.tree.column("check", width=55, anchor="center", stretch=False)
        self.tree.column("label", width=815, anchor="w")
        self.tree.pack(side="left", fill="both", expand=True)
        scroll = ttk.Scrollbar(tree_frame, orient="vertical", command=self.tree.yview)
        scroll.pack(side="right", fill="y")
        self.tree.configure(yscrollcommand=scroll.set)
        self.tree.bind("<Button-1>", self._on_click)

        bottom = ttk.Frame(self.root, padding=8)
        bottom.pack(fill="x")
        self.export_btn = ttk.Button(bottom, text="Export Selected Plans", command=self.export_selected)
        self.export_btn.pack(side="left")
        ttk.Label(bottom, text="Export data:").pack(side="left", padx=(12, 2))
        self.var_ct = tk.BooleanVar(value=True)
        self.var_rs = tk.BooleanVar(value=True)
        self.var_rp = tk.BooleanVar(value=True)
        self.var_rd = tk.BooleanVar(value=True)
        self.var_dvh = tk.BooleanVar(value=False)
        ttk.Checkbutton(bottom, text="CT", variable=self.var_ct).pack(side="left")
        ttk.Checkbutton(bottom, text="RTSTRUCT", variable=self.var_rs).pack(side="left")
        ttk.Checkbutton(bottom, text="RTPLAN", variable=self.var_rp).pack(side="left")
        ttk.Checkbutton(bottom, text="RTDOSE", variable=self.var_rd).pack(side="left")
        ttk.Checkbutton(bottom, text="DVH", variable=self.var_dvh).pack(side="left")
        self.progress = ttk.Progressbar(bottom, mode="indeterminate")
        self.progress.pack(side="left", fill="x", expand=True, padx=8)

        self.log_text = tk.Text(self.root, height=11, state="disabled", wrap="word")
        self.log_text.pack(fill="both", padx=8, pady=(0, 8))

    def log(self, msg):
        self.msg_queue.put(msg)

    def _drain_queue(self):
        try:
            while True:
                msg = self.msg_queue.get_nowait()
                self.log_text.configure(state="normal")
                self.log_text.insert("end", msg + "\n")
                self.log_text.see("end")
                self.log_text.configure(state="disabled")
        except queue.Empty:
            pass
        self.root.after(100, self._drain_queue)

    # ---- actions ------------------------------------------------------------
    def choose_tars(self):
        files = filedialog.askopenfilenames(
            title="Select Pinnacle backup .tar files",
            filetypes=[("tar files", "*.tar"), ("All files", "*.*")],
        )
        if files:
            self.tar_files = list(files)
            self._clear_scan_results()
            self.log(f"Selected {len(files)} .tar file(s); cleared previous scan results.")
            self._update_tar_combo()

    def _update_tar_combo(self):
        self._hide_tar_tooltip()
        n = len(self.tar_files)
        if n:
            self.tar_combo["values"] = self.tar_files
            self.tar_combo.set(f"{n} file(s) selected (click to expand)")
        else:
            self.tar_combo["values"] = []
            self.tar_combo.set("No files selected")

    # ---- tooltips -----------------------------------------------------------
    def _setup_tar_tooltip(self):
        """Bind hover tooltips for the tar dropdown entries and the field."""
        self._hide_tip_cmd = self.root.register(self._hide_tar_tooltip)
        self._list_motion_cmd = self.root.register(self._on_tar_list_motion)
        try:
            self.root.update_idletasks()
            popdown = str(self.root.tk.call(
                "ttk::combobox::PopdownWindow", self.tar_combo))
            self._tar_popdown_path = popdown
            for child in self.root.tk.call("winfo", "children", f"{popdown}.f"):
                child = str(child)
                if str(self.root.tk.call("winfo", "class", child)) == "Listbox":
                    self.root.tk.call("bind", child, "<Motion>",
                                      f"{self._list_motion_cmd} %W %x %y")
                    self.root.tk.call("bind", child, "<Leave>", self._hide_tip_cmd)
                    self.root.tk.call("bind", child, "<ButtonPress-1>", self._hide_tip_cmd)
                    self.root.tk.call("bind", child, "<Unmap>", self._hide_tip_cmd)
                    break
        except tk.TclError:
            pass
        self.tar_combo.bind("<Motion>", self._on_tar_field_motion, add="+")
        self.tar_combo.bind("<Leave>", lambda _e: self._hide_tar_tooltip(), add="+")
        self.tar_combo.bind("<ButtonPress-1>", lambda _e: self._hide_tar_tooltip(), add="+")

    def _create_tooltip(self):
        tip = tk.Toplevel(self.root)
        tip.withdraw()
        tip.overrideredirect(True)
        try:
            tip.attributes("-topmost", True)
        except tk.TclError:
            pass
        label = tk.Label(
            tip, text="", justify="left", anchor="w",
            background="#ffffe0", foreground="#000000",
            relief="solid", borderwidth=1, padx=6, pady=4, wraplength=720,
        )
        label.pack()
        self._tooltip = tip
        self._tooltip_label = label

    def _show_tar_tooltip(self, text, x_root, y_root):
        if not text:
            self._hide_tar_tooltip()
            return
        if self._tooltip is None or not self._tooltip.winfo_exists():
            self._create_tooltip()
        self._tooltip_label.configure(text=text)
        self._tooltip.update_idletasks()
        w = self._tooltip.winfo_reqwidth()
        h = self._tooltip.winfo_reqheight()
        sw = self._tooltip.winfo_screenwidth()
        sh = self._tooltip.winfo_screenheight()
        x = x_root + 18
        if x + w > sw - 8:
            x = x_root - w - 18
        y = y_root + 22
        if y + h > sh - 8:
            y = y_root - h - 12
        x = max(8, min(x, sw - w - 8))
        y = max(8, min(y, sh - h - 8))
        self._tooltip.geometry(f"+{x}+{y}")
        self._tooltip.deiconify()
        self._tooltip.lift()

    def _hide_tar_tooltip(self):
        if self._tooltip is not None and self._tooltip.winfo_exists():
            self._tooltip.withdraw()

    def _on_tar_field_motion(self, event):
        """Hovering the closed field shows the full paths of all selected tars."""
        if self._tar_popdown_path:
            try:
                if self.root.tk.call("winfo", "ismapped", self._tar_popdown_path):
                    self._hide_tar_tooltip()
                    return
            except tk.TclError:
                pass
        if not self.tar_files:
            self._hide_tar_tooltip()
            return
        limit = 12
        text = "\n".join(self.tar_files[:limit])
        if len(self.tar_files) > limit:
            text += f"\n... (+{len(self.tar_files) - limit} more)"
        self._show_tar_tooltip(text, event.x_root, event.y_root)

    def _on_tar_list_motion(self, widget_path, x, y):
        """Show the full path of the dropdown entry under the pointer."""
        try:
            x = int(float(x))
            y = int(float(y))
            idx = int(self.root.tk.call(str(widget_path), "nearest", y))
            bbox = self.root.tk.call(str(widget_path), "bbox", idx)
            if not bbox:
                self._hide_tar_tooltip()
                return
            bx, by, bw, bh = (int(float(v)) for v in bbox)
            if not (bx <= x <= bx + bw and by <= y <= by + bh):
                self._hide_tar_tooltip()
                return
            text = str(self.root.tk.call(str(widget_path), "get", idx))
        except (tk.TclError, ValueError):
            self._hide_tar_tooltip()
            return
        if not text:
            self._hide_tar_tooltip()
            return
        self._show_tar_tooltip(
            text, self.root.winfo_pointerx(), self.root.winfo_pointery())

    def _on_tar_select(self, _event):
        # keep the summary text; the dropdown itself already listed the files
        self._update_tar_combo()

    def _clear_scan_results(self):
        """Drop the previously scanned patients and the tree view entries."""
        self.patients = []
        self.tree.delete(*self.tree.get_children())

    def scan(self):
        if not self.tar_files:
            messagebox.showwarning("Warning", "Please select .tar file(s) first")
            return
        self.log("Scanning .tar files ...")
        self._clear_scan_results()
        for t in self.tar_files:
            self.log(f"  Scanning {os.path.basename(t)} ...")
            try:
                self.patients.extend(core.scan_tar(t))
            except Exception as e:
                self.log(f"  [Error] scan failed: {e}")
        self.log(f"Found {len(self.patients)} patient(s).")
        self._populate()

    def _populate(self):
        self.tree.delete(*self.tree.get_children())
        for i, p in enumerate(self.patients):
            pid = f"p{i}"
            label = f"{p['dir_name']}    {p['name']}    (MRN {p['mrn']})    {len(p['plans'])} plan(s)"
            self.tree.insert("", "end", iid=pid, text="", values=("☐", label), open=False)
            for j, pl in enumerate(p["plans"]):
                pj = f"p{i}_pl{j}"
                self.tree.insert(pid, "end", iid=pj, text="",
                                 values=("☐", f"Plan_{pl['plan_id']}    {pl['plan_name']}"))

    def _on_click(self, event):
        iid = self.tree.identify_row(event.y)
        col = self.tree.identify_column(event.x)
        if not iid or col != "#1":
            return
        self._toggle(iid)

    def _toggle(self, iid):
        if "_pl" not in iid:
            # patient node -> toggle all children
            children = self.tree.get_children(iid)
            if not children:
                return
            all_checked = all(self.tree.set(c, "check") == "☑" for c in children)
            new = "☐" if all_checked else "☑"
            self.tree.set(iid, "check", new)
            for c in children:
                self.tree.set(c, "check", new)
        else:
            cur = self.tree.set(iid, "check")
            new = "☐" if cur == "☑" else "☑"
            self.tree.set(iid, "check", new)
            parent = self.tree.parent(iid)
            if parent:
                children = self.tree.get_children(parent)
                states = [self.tree.set(c, "check") for c in children]
                if all(s == "☑" for s in states):
                    self.tree.set(parent, "check", "☑")
                elif any(s == "☑" for s in states):
                    self.tree.set(parent, "check", "◐")
                else:
                    self.tree.set(parent, "check", "☐")

    def _set_all(self, checked):
        ch = "☑" if checked else "☐"
        for p_iid in self.tree.get_children(""):
            self.tree.set(p_iid, "check", ch)
            for c in self.tree.get_children(p_iid):
                self.tree.set(c, "check", ch)

    def _collect_checked(self):
        """Return list of (patient_idx, plan_idx) for checked plans."""
        result = []
        for p_iid in self.tree.get_children(""):
            pi = int(p_iid[1:])
            for c in self.tree.get_children(p_iid):
                if self.tree.set(c, "check") == "☑":
                    pj = int(c.split("_pl")[1])
                    result.append((pi, pj))
        return result

    def export_selected(self):
        checked = self._collect_checked()
        if not checked:
            messagebox.showinfo("Info", "Please check the plan(s) to export")
            return
        types = set()
        if self.var_ct.get():
            types.add("CT")
        if self.var_rs.get():
            types.add("RTSTRUCT")
        if self.var_rp.get():
            types.add("RTPLAN")
        if self.var_rd.get():
            types.add("RTDOSE")
        if not types:
            messagebox.showinfo("Info", "Please check at least one data type (CT/RTSTRUCT/RTPLAN/RTDOSE)")
            return
        out_dir = filedialog.askdirectory(title="Select output directory")
        if not out_dir:
            return
        self.export_btn.configure(state="disabled")
        self.progress.start(12)
        # Snapshot the scan results so that loading new tar files while an
        # export is running (which clears self.patients) cannot corrupt it.
        threading.Thread(
            target=self._export_worker,
            args=(checked, types, out_dir, list(self.patients), list(self.tar_files)),
            daemon=True,
        ).start()

    def _export_worker(self, checked, types, out_dir, patients, tar_files):
        work_dir = tempfile.mkdtemp(prefix="pinnacle_export_")
        try:
            for pi, pj in checked:
                patient = patients[pi]
                plan = patient["plans"][pj]
                plan_dir = f"Plan_{plan['plan_id']}"
                tar = self._find_tar_for(patient["dir_name"], patients, tar_files)
                if tar is None:
                    self.log(f"[Error] tar file not found for {patient['dir_name']}")
                    continue
                self.log(f"=== Exporting {patient['dir_name']} / {plan_dir} ({plan['plan_name']}) ===")
                try:
                    core.export_plan(tar, patient["dir_name"], plan_dir, out_dir, work_dir,
                                     progress=self.log, types=types, with_dvh=self.var_dvh.get())
                except Exception as e:
                    self.log(f"[Error] export failed: {e}")
            self.log("All done.")
        finally:
            self.root.after(0, self._export_done)

    def _find_tar_for(self, patient_dir_name, patients=None, tar_files=None):
        patients = self.patients if patients is None else patients
        tar_files = self.tar_files if tar_files is None else tar_files
        for p in patients:
            if p["dir_name"] == patient_dir_name:
                return p.get("tar_path") or (tar_files[0] if tar_files else None)
        return tar_files[0] if tar_files else None

    def _export_done(self):
        self.progress.stop()
        self.export_btn.configure(state="normal")


def _selftest(args):
    """Headless self-test (used to verify a frozen/PyInstaller build).

    Usage: PinnacleBackupExporter.exe --selftest <tar> <outdir> <logfile>
    """
    import traceback

    lines = []

    def log(msg):
        lines.append(str(msg))

    log_path = args[2] if len(args) > 2 else os.path.join(
        tempfile.gettempdir(), "pinnacle_selftest.log")

    def finish():
        try:
            with open(log_path, "w", encoding="utf-8") as f:
                f.write("\n".join(lines))
        except Exception:
            pass

    try:
        import numpy
        import pydicom
        import pinnacle_core as core
        import _make_rtplan  # noqa: F401
        import _make_rtdose  # noqa: F401
        import _make_rtstruct  # noqa: F401
        import _make_dvh  # noqa: F401
        log("imports ok: numpy=%s pydicom=%s" % (numpy.__version__, pydicom.__version__))
    except Exception:
        log(traceback.format_exc())
        finish()
        return

    if len(args) < 2:
        log("usage: --selftest <tar> <outdir> <logfile>")
        finish()
        return

    tar, out_dir = args[0], args[1]
    work_dir = os.path.join(tempfile.gettempdir(), "pinnacle_selftest_work")
    try:
        patients = core.scan_tar(tar)
        log("scan: %d patient(s)" % len(patients))
        for p in patients:
            log("  %s %s mrn=%s plans=%s" % (
                p["dir_name"], p["name"], p["mrn"],
                [(pl["plan_id"], pl["plan_name"]) for pl in p["plans"]]))
        if not patients:
            log("no patients found")
            finish()
            return
        p = patients[0]
        pl = p["plans"][0]
        plan_dir = "Plan_%s" % pl["plan_id"]
        log("exporting %s / %s (%s)" % (p["dir_name"], plan_dir, pl["plan_name"]))
        res = core.export_plan(tar, p["dir_name"], plan_dir, out_dir, work_dir,
                               progress=log, with_dvh=False)
        rtp, rtd, ct, rts, meta = res
        log("export ok: rtp=%s rtd=%s rts=%s ct=%d meta=%s" % (rtp, rtd, rts, len(ct), meta))
        for f in (rtp, rtd, rts):
            try:
                log("  %s: %d bytes" % (os.path.basename(f), os.path.getsize(f)))
            except Exception:
                pass
    except Exception:
        log(traceback.format_exc())

    finish()


def main():
    root = tk.Tk()
    PinnacleApp(root)
    root.mainloop()


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--selftest":
        _selftest(sys.argv[2:])
    else:
        main()
