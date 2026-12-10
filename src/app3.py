"""
NiceGUI front end for the HWO  + POLLUX SNR calculator.

Normally started with the `pollux_etc` command. For development:

    cd src
    python app.py --reload

Requires: nicegui>=2.0 plotly numpy (plus the local modules get_pollux_spectra,
pollux_snr_util, Telescope, planet_sim).

Features:
  * Spectroscopy and polarimetry modes of POLLUX on HWO.
  * Library sources (templates and distance-scaled models) or uploaded CSV.
  * Optional redshift: wavelengths are shifted to the OBSERVED frame,
    lambda_obs = lambda_rest * (1+z). All plots show observed wavelength.
  * Optional flux normalization to a user-given AB magnitude at an
    observed-frame reference wavelength.
"""
import argparse
import io
import re

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from nicegui import run as ng_run
from nicegui import ui
from plotly.subplots import make_subplots

import get_pollux_spectra
import pollux_snr_util as psu
import Telescope as T

PARSEC2AU = 206264.80624538
C_AA = 2.99792458e18  # speed of light in Å/s

# Colour palette
C_MID = "#8D7E9D"    # muted purple
C_BG = "#F9F8FA"     # near white
C_DARK = "#363D8D"   # deep indigo
C_LIGHT = "#BDBBCA"  # light lavender grey
C_BLUE = "#1E4C96"   # blue
C_FLUX = "#8B0000"   # dark red (flux trace)
C_SNR = "#006400"    # dark green (S/N trace)

# Instrument modes for each observing type
MODES = {
    "Spectroscopy": ["MUV", "NUV", "OPT", "NIR"],
    "Polarimetry": ["FUVPOL", "MUVPOL", "NUVPOL", "OPTPOL", "NIRPOL"],
}
DEFAULT_MODE = {"Spectroscopy": "MUV", "Polarimetry": "MUVPOL"}

# Sources come from get_pollux_spectra. "Templates" are used as provided;
# "Models" are spectral-type models whose flux is scaled to a distance.
# Names are passed to get_pollux_spectra.add_spectrum_to_library() unchanged.
TEMPLATES = [
    "Procyon", "Tau Ceti", "HD 120411", "V Eps Eri", "WASP-33", "TRAPPIST-1",
    "GJ 832", "GJ 729", "HD 40307", "Classical T Tauri",
    "G191B2B (WD)", "GD71 (WD)", "GD153 (WD)", "QSO", "10 Myr Starburst",
    "Galaxy with f_esc, HI=1, HeI=1", "Galaxy with f_esc, HI=0.001, HeI=1",
    "Orion Nebula", "Starburst, No Dust", "Starburst, E(B-V) = 0.6",
]
MODELS = ["M7", "M3", "M1", "K2", "K2V", "G8", "G2V", "G0V", "F5", "A8"]
SOURCES = {"Model": MODELS, "Template": TEMPLATES}
DEFAULT_SOURCE = {"Model": "K2", "Template": "Procyon"}

FLUX_LABEL = "Flux [erg cm⁻² s⁻¹ Å⁻¹]"
WAVE_LABEL = "Observed wavelength [Å]"

											  

# ============================================================================
#   Redshift for the extragalectic sources
# ============================================================================
def fct_redshift_rest_to_obs(wavelength_rest, redshift):
    """Observed wavelength from rest wavelength and redshift.

    Parameters
    ----------
    wavelength_rest : float or array
        Rest wavelength in Å.
    redshift : float

    Returns
    -------
    Observed wavelength in Å: lambda_obs = lambda_rest * (1+z).
    """
    return wavelength_rest * (1.0 + redshift)


def fct_redshift_obs_to_rest(wavelength_obs, redshift):
    """Rest wavelength from observed wavelength and redshift.

    Parameters
    ----------
    wavelength_obs : float or array
        Observed wavelength in Å.
    redshift : float

    Returns
    -------
    Rest wavelength in Å: lambda_rest = lambda_obs / (1+z).
    """
    return wavelength_obs / (1.0 + redshift)


def apply_redshift(wave_rest, flux_rest, redshift):
    """Shift a rest-frame spectrum to the observed frame.

    Wavelengths are stretched by (1+z). The flux density f_lambda is divided
    by (1+z) so that the integrated flux is conserved when only the wavelength
    axis is stretched (the spectral shape is what matters here; the absolute
    level is usually re-set by the magnitude normalization).

    Returns (wave_obs, flux_obs).
    """
    if redshift == 0:
        return wave_rest, flux_rest
    return fct_redshift_rest_to_obs(wave_rest, redshift), flux_rest / (1.0 + redshift)


# ============================================================================
#   Magnitude normalization
# ============================================================================
def normalize_to_ab_mag(wave_obs, flux, mag_ab, lambda_ref, half_width=50.0):
    """Rescale f_lambda so the spectrum has magnitude mag_ab (AB system)
    at the OBSERVED reference wavelength lambda_ref [Å].

    The current flux is band-averaged over lambda_ref +/- half_width,
    converted to f_nu, and the whole spectrum is multiplied by the ratio to
    the target f_nu = 10**(-0.4 * (mag_ab + 48.6)) [erg/s/cm2/Hz].

    Returns the rescaled flux array.
    """
    sel = (wave_obs >= lambda_ref - half_width) & (wave_obs <= lambda_ref + half_width)
    if not sel.any():
        raise ValueError(
            f"Reference wavelength {lambda_ref:.0f} Å is outside the "
            f"spectrum ({wave_obs[0]:.0f}-{wave_obs[-1]:.0f} Å, observed frame)."
        )
    if sel.sum() > 1:
        flam_ref = np.trapz(flux[sel], wave_obs[sel]) / np.ptp(wave_obs[sel])
    else:
        flam_ref = float(flux[sel][0])
    fnu_now = flam_ref * lambda_ref**2 / C_AA  # f_lambda -> f_nu
    if fnu_now <= 0:
        raise ValueError(
            "The spectrum has non-positive flux at the reference wavelength; "
            "it cannot be normalized to a magnitude."
        )
    fnu_target = 10.0 ** (-0.4 * (mag_ab + 48.6))
    return flux * (fnu_target / fnu_now)


# ----------------------------------------------------------------------------
# Loading sources
# ----------------------------------------------------------------------------
def parse_spectrum(content: bytes):
    """Parse a two-column CSV: wavelength [Å], flux at Earth [erg/s/cm2/Å].

    Lines starting with '#' and a text header row are ignored. Returns
    (wave, flux, notes), where notes is a list of non-fatal warnings.
    """
    try:
        df = pd.read_csv(io.BytesIO(content), header=None, comment="#",
                         skipinitialspace=True, usecols=[0, 1])
    except Exception:
        raise ValueError("Could not read two comma-separated columns.")
    df = df.apply(pd.to_numeric, errors="coerce").dropna()   # drops a text header row
    df = df[np.isfinite(df.values).all(axis=1)]
    df = df.sort_values(0).drop_duplicates(0)
    if len(df) < 10:
        raise ValueError("Fewer than 10 valid numeric rows found.")
    wave = df[0].to_numpy(float)
    flux = df[1].to_numpy(float)

    notes = []
    if wave.max() < 100:
        notes.append("Wavelengths look like nm or µm; they are expected in Å.")
    if (flux < 0).any():
        notes.append("The file contains negative flux values.")
    return wave, flux, notes


def load_library_source(name, is_model, distance):
    """Load a source from get_pollux_spectra. Returns (wave, flux at Earth,
    distance used). The library entry is never mutated."""
    spec_dict = get_pollux_spectra.add_spectrum_to_library(name)
    if name not in spec_dict:
        raise KeyError(
            f"Source '{name}' was not found in the spectral library. "
            f"Available keys: {', '.join(map(str, spec_dict))}"
        )
    spec = spec_dict[name]
    wave = np.array(spec.wave, dtype=float)  # copies: never mutate the library
    flux = np.array(spec.flux, dtype=float)

    # Defensive sort: uploads are sorted at parse time, library spectra may not be.
    order = np.argsort(wave)
    wave, flux = wave[order], flux[order]

    if is_model:
        flux = flux / (distance * PARSEC2AU) ** 2  # inverse-square scaling to Earth
						
								
        return wave, flux, distance
    return wave, flux, None


def prepare_spectrum(wave, flux, redshift, mag_ab=None, lambda_ref=None):
    """Apply redshift and optional AB-magnitude normalization to a spectrum.

    Returns (wave_obs, flux_obs). The magnitude reference wavelength is in
    the OBSERVED frame, so normalization is done after the redshift.
    """
    wave = np.asarray(wave, dtype=float)
    flux = np.asarray(flux, dtype=float)
    wave, flux = apply_redshift(wave, flux, redshift)
    if mag_ab is not None:
        flux = normalize_to_ab_mag(wave, flux, mag_ab, lambda_ref)
    return wave, flux


# ----------------------------------------------------------------------------
# Core calculation
# ----------------------------------------------------------------------------
def run_snr(aperture, temperature, diff_limit, mode, extime, name, wave, flux,
            distance=None, redshift=0.0, mag_ab=None, lambda_ref=None):
    """Simulate an exposure. `wave`/`flux` must already be in the observed
    frame; redshift/mag_ab/lambda_ref are only recorded in the output header.
    """
    luvoir = T.Telescope(aperture, temperature, diff_limit)
    pollux = T.Spectropolarimeter()
    pollux.set_mode(mode)
    lo, hi = pollux.lambda_range

    wave = np.asarray(wave, dtype=float)
    flux = np.asarray(flux, dtype=float)
    if wave[-1] < lo or wave[0] > hi:
        raise ValueError(
            f"The spectrum ({wave[0]:.0f}-{wave[-1]:.0f} Å, observed frame) "
            f"does not overlap mode {mode} ({lo:.0f}-{hi:.0f} Å)."
        )

    snr, source_counts, bef_int, b_counts = psu.simulate_exposure(
        luvoir, pollux, wave, flux, extime
    )
    snr = np.asarray(snr)
    source_counts = np.asarray(source_counts)
    bef_int = np.asarray(bef_int)

    st = psu.find_nearest(wave, lo)
    en = psu.find_nearest(wave, hi)

    warning = None
    if wave[-1] < hi or wave[0] > lo:
        warning = (
            f"For mode {mode}, the source spectrum does not cover the "
            "entire instrument bandwidth."
        )

    header = psu.text_head_generator(
        pollux, name, **({"distance": distance} if distance is not None else {})
    )
    # Make the downloaded table self-describing.
    if redshift:
        header += f"\n redshift z = {redshift:g} (wavelengths are observed frame)"
    if mag_ab is not None:
        header += (f"\n flux normalized to m_AB = {mag_ab:.2f} "
                   f"at {lambda_ref:.0f} Å (observed frame)")

    return dict(
        pollux=pollux, name=name, mode=mode, wave=wave, flux=flux,
        snr=snr, source_counts=source_counts, bef_int=bef_int, st=st, en=en,
        header=header, warning=warning, aperture=aperture,
    )


# ----------------------------------------------------------------------------
# Figures and tables
# ----------------------------------------------------------------------------
def style_figure(fig, height=720):
    fig.update_layout(
        template="plotly_white", height=height, paper_bgcolor=C_BG, plot_bgcolor=C_BG,
        font=dict(color=C_DARK), margin=dict(l=70, r=20, t=50, b=50),
    )
    fig.update_xaxes(gridcolor=C_LIGHT, linecolor=C_MID, zeroline=False)
    fig.update_yaxes(gridcolor=C_LIGHT, linecolor=C_MID, zeroline=False)
    return fig


def empty_figure(message="Press 'Calculate S/N Ratio' to see results"):
    fig = go.Figure()
    fig.update_layout(
        xaxis=dict(visible=False), yaxis=dict(visible=False),
        annotations=[dict(text=message, showarrow=False, font=dict(size=16))],
    )
    return style_figure(fig)


def preview_figure(name, wave, flux):
    fig = go.Figure(go.Scattergl(x=wave, y=flux, mode="lines",
                                 line=dict(color=C_BLUE, width=1.5)))
    fig.update_layout(
        title=f"Uploaded spectrum: {name} (as uploaded, rest frame)",
        showlegend=False,
        xaxis_title="Wavelength [Å]", yaxis_title=FLUX_LABEL,
        yaxis_exponentformat="e",
    )
    return style_figure(fig)


def make_figure(r):
    pollux, wave, st, en = r["pollux"], r["wave"], r["st"], r["en"]
    lo, hi = pollux.lambda_range
    aeff = pollux.aeff * np.pi * (r["aperture"] * 1.0e2 / 2.0) ** 2

    fig = make_subplots(
        rows=2, cols=2,
        specs=[[{}, {"rowspan": 2}], [{}, None]],
        column_widths=[0.62, 0.38],
        horizontal_spacing=0.09, vertical_spacing=0.14,
        subplot_titles=(
            f"Flux vs Observed Wavelength ({r['name']})",
            "Effective area",
            f"S/N Ratio vs Observed Wavelength "
            f"({r['name']}, {pollux.name} mode {pollux.mode_name})",
        ),
    )
    fig.add_trace(go.Scattergl(x=wave, y=r["flux"], mode="lines", name="Flux",
                               line=dict(color=C_FLUX, width=1.5)), row=1, col=1)
    fig.add_trace(go.Scattergl(x=wave, y=r["snr"], mode="lines", name="S/N",
                               line=dict(color=C_SNR, width=1.5)), row=2, col=1)
    fig.add_trace(go.Scattergl(x=np.asarray(pollux.wave), y=np.asarray(aeff),
                               mode="lines", name="A_eff",
                               line=dict(color=C_MID, width=1.5)), row=1, col=2)

    # Flux and SNR panels share the x axis, limited to the instrument band
    fig.update_xaxes(range=[lo, hi], row=1, col=1)
    fig.update_xaxes(range=[lo, hi], matches="x", row=2, col=1)
    fig.update_yaxes(range=[0, float(np.max(r["flux"][st:en])) * 1.05], row=1, col=1)
    fig.update_xaxes(title_text=WAVE_LABEL)
    fig.update_yaxes(title_text=FLUX_LABEL, exponentformat="e", row=1, col=1)
    fig.update_yaxes(title_text="S/N per resel", row=2, col=1)
    fig.update_yaxes(title_text="Effective area [cm²]", exponentformat="e",
                     row=1, col=2)
    fig.update_layout(showlegend=False, hovermode="x unified")
    return style_figure(fig)


def snr_table_bytes(r):
    """Same text table the original script writes to output/.
    Wavelength column is in the observed frame."""
    st, en = r["st"], r["en"]
    buf = io.StringIO()
    np.savetxt(
        buf,
        np.c_[r["wave"][st:en], r["flux"][st:en], r["bef_int"][st:en],
              r["source_counts"][st:en], r["snr"][st:en]],
        header=r["header"],
        fmt=["% 9.3f", "% 12.5e", "% 12.5e", "% 12.5e", "% 12.5e"],
    )
    return buf.getvalue().encode()


def file_stem(r):
    """Safe file name stem, e.g. hwo_GD71_WD_NIR_snr."""
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", str(r["name"])).strip("_")
    return f"hwo_{name}_{r['mode']}_snr"


# ----------------------------------------------------------------------------
# UI (one independent state per browser session)
# ----------------------------------------------------------------------------
@ui.page("/")
def index():
    state = {"result": None, "upload": None}

    ui.page_title("POLLUX ETC")
    ui.colors(primary=C_DARK, secondary=C_MID, accent=C_BLUE, positive=C_BLUE,
              info=C_MID)
    ui.query("body").style(f"background-color: {C_BG}")

    with ui.header().classes("items-center"):
        ui.label("HWO + POLLUX: S/N Ratio calculator").classes("text-h6")

    with ui.left_drawer(fixed=True, bordered=True).props("width=330").classes("gap-1") \
            .style("background-color: rgba(189, 187, 202, 0.35)"):
        # ---- Instrument
        ui.label("Instrument").classes("text-subtitle1 text-bold")
        obs_type = ui.toggle(list(MODES), value="Spectroscopy") \
            .props("spread no-caps").classes("w-full")
        mode = ui.select(MODES["Spectroscopy"], value=DEFAULT_MODE["Spectroscopy"],
                         label="POLLUX mode").classes("w-full")
        extime = ui.number("Exposure time [hours]", value=1.0, min=0.001, step=0.5,
                           format="%.3f").classes("w-full")

        def on_type_change(e):
            mode.set_options(MODES[e.value], value=DEFAULT_MODE[e.value])

        obs_type.on_value_change(on_type_change)

        # ---- Source
        ui.separator()
        ui.label("Source").classes("text-subtitle1 text-bold")
        source_type = ui.toggle(["Model", "Template", "Upload"], value="Model") \
            .props("spread no-caps").classes("w-full")
        template = ui.select(SOURCES["Model"], value=DEFAULT_SOURCE["Model"],
                             label="Source", with_input=True).classes("w-full")
        distance = ui.number("Distance [pc]", value=10, min=0.01).classes("w-full")
        upload_box = ui.column().classes("w-full gap-1")

        # Library sources need a dropdown; only models are scaled to a distance;
        # uploads are used as provided (flux at Earth).
        template.bind_visibility_from(source_type, "value",
                                      backward=lambda v: v != "Upload")
        distance.bind_visibility_from(source_type, "value",
                                      backward=lambda v: v == "Model")
        upload_box.bind_visibility_from(source_type, "value",
                                        backward=lambda v: v == "Upload")

        def is_model():
            return source_type.value == "Model"

        def is_upload():
            return source_type.value == "Upload"

        def on_source_change(e):
            if e.value != "Upload":
                template.set_options(SOURCES[e.value], value=DEFAULT_SOURCE[e.value])

        source_type.on_value_change(on_source_change)

        async def handle_upload(e):
            # NiceGUI 3.x passes e.file; NiceGUI 2.x passes e.content and e.name
            if hasattr(e, "file"):
                name, content = e.file.name, await e.file.read()
            else:
                name, content = e.name, e.content.read()
            try:
                wave, flux, notes = parse_spectrum(content)
            except ValueError as err:
                state["upload"] = None
                upload_info.set_text(f"Error: {err}")
                ui.notify(str(err), type="negative")
                plot.figure = empty_figure("The uploaded file could not be parsed.")
                plot.update()
                return
            state["upload"] = dict(name=name, wave=wave, flux=flux)
            upload_info.set_text(
                f"{name}: {len(wave)} points, {wave[0]:.0f}-{wave[-1]:.0f} Å")
            for n in notes:
                ui.notify(n, type="warning")
            plot.figure = preview_figure(name, wave, flux)
            plot.update()

        with upload_box:
            ui.upload(on_upload=handle_upload, auto_upload=True, max_files=1,
                      max_file_size=20_000_000,
                      label="CSV: wavelength [Å], flux [erg/s/cm²/Å]") \
                .props('accept=".csv,.txt,.dat" flat bordered').classes("w-full")
            upload_info = ui.label("No file loaded").classes("text-caption")
            ui.label("Flux must be at Earth; no distance scaling is applied.") \
                .classes("text-caption")

        # ---- Redshift and magnitude (important for extragalactic sources)
        ui.separator()
        ui.label("Redshift & magnitude").classes("text-subtitle1 text-bold")
        redshift = ui.number("Redshift z", value=0.0, min=0.0, step=0.01,
                             format="%.4f").classes("w-full") \
            .tooltip("Wavelengths are shifted to the observed frame: "
                     "λ_obs = λ_rest × (1+z)")
        norm_mag = ui.switch("Normalize to AB magnitude", value=False)
        with ui.row().classes("w-full gap-1").bind_visibility_from(norm_mag, "value"):
            mag_value = ui.number("m_AB", value=20.0, step=0.1,
                                  format="%.2f").classes("flex-1")
            mag_lambda = ui.number("λ_ref [Å] (observed)", value=3000.0,
                                   min=100).classes("flex-1")
        ui.label("Magnitude normalization overrides the distance scaling.") \
            .classes("text-caption").bind_visibility_from(norm_mag, "value")

        # ---- Telescope
        ui.separator()
        with ui.expansion("Telescope (HWO)", icon="settings").classes("w-full"):
            aperture = ui.number("Aperture [m]", value=8.0, min=0.1).classes("w-full")
            temperature = ui.number("Temperature [K]", value=280.0, min=1) \
                .classes("w-full")
            diff_limit = ui.number("Diffraction limit [nm]", value=500.0, min=1) \
                .classes("w-full")

        run_btn = ui.button("Calculate S/N Ratio", icon="calculate") \
																								 
            .classes("w-full mt-2")
        dl_txt = ui.button("Download S/N Ratio table (.txt)", icon="download") \
            .props("outline").classes("w-full mt-2")
        dl_html = ui.button("Download interactive plot (.html)", icon="download") \
            .props("outline").classes("w-full mt-2")
        dl_txt.disable()
        dl_html.disable()

    # ---- Main area
    with ui.column().classes("w-full"):
        status = ui.column().classes("w-full gap-1")
        with ui.card().classes("w-full"):
            plot = ui.plotly(empty_figure()).classes("w-full")

    styles = {
        "info": f"background-color: {C_LIGHT}; color: {C_DARK}",
        "ok": f"background-color: {C_LIGHT}; color: {C_DARK}",
        "warn": f"background-color: {C_MID}; color: {C_BG}",
        "error": "background-color: #F8D7DA; color: #7A1C25",  # errors keep a red tone
    }

    def show_message(text, kind):
        with status:
            ui.label(text).classes("rounded p-3 w-full").style(styles[kind])

    show_message("Set the parameters and press 'Calculate S/N Ratio'.", "info")

    async def compute():
        values = [aperture.value, temperature.value, diff_limit.value,
                  extime.value, redshift.value]
        if any(v is None for v in values) or (is_model() and distance.value is None):
            ui.notify("Please fill in all numeric fields.", type="warning")
            return
        if norm_mag.value and (mag_value.value is None or mag_lambda.value is None):
            ui.notify("Please fill in the magnitude and reference wavelength.",
                      type="warning")
            return
        if is_upload() and state["upload"] is None:
            ui.notify("Upload a spectrum first.", type="warning")
            return

        status.clear()
        run_btn.props("loading")
        run_btn.disable()
        try:
            if is_upload():
                up = state["upload"]
                name, wave, flux, dist = up["name"], up["wave"], up["flux"], None
            else:
                name = template.value
                wave, flux, dist = await ng_run.io_bound(
                    load_library_source, name, is_model(),
                    distance.value if is_model() else None)

            # Redshift (observed frame) and optional magnitude normalization.
            z = float(redshift.value or 0.0)
            mag = float(mag_value.value) if norm_mag.value else None
            lref = float(mag_lambda.value) if norm_mag.value else None
            wave, flux = await ng_run.io_bound(
                prepare_spectrum, wave, flux, z, mag, lref)
            if z > 0:
                name = f"{name} (z={z:g})"
            if mag is not None:
                dist = None  # distance scaling is overridden by normalization

            r = await ng_run.io_bound(
                run_snr, aperture.value, temperature.value, diff_limit.value,
                mode.value, extime.value, name, wave, flux, dist, z, mag, lref)
        except Exception as e:  # show errors in the page instead of crashing
            state["result"] = None
            dl_txt.disable()
            dl_html.disable()
            show_message(f"{type(e).__name__}: {e}", "error")
        else:
            state["result"] = r
            plot.figure = make_figure(r)
            plot.update()
            dl_txt.enable()
            dl_html.enable()
            if r["warning"]:
                show_message("WARNING: " + r["warning"], "warn")
            show_message(
                f"SNR computed for HWO with {r['pollux'].name} in mode "
                f"{r['pollux'].mode_name} for target {r['name']}.", "ok")
        finally:
            run_btn.props(remove="loading")
            run_btn.enable()

    def download_txt():
        r = state["result"]
        if r is not None:
            ui.download.content(snr_table_bytes(r), file_stem(r) + ".txt",
                                "text/plain")

    def download_html():
        r = state["result"]
        if r is not None:
            html = make_figure(r).to_html(include_plotlyjs="cdn").encode()
            ui.download.content(html, file_stem(r) + ".html", "text/html")

    run_btn.on_click(compute)
    dl_txt.on_click(download_txt)
    dl_html.on_click(download_html)


def main(host="127.0.0.1", port=8000, show=True, reload=False):
    ui.run(host=host, port=port, title="POLLUX ETC", favicon="🔭", show=show,
           reload=reload)


if __name__ in {"__main__", "__mp_main__"}:
    parser = argparse.ArgumentParser()
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8000)
    parser.add_argument("--no-browser", action="store_true")
    parser.add_argument("--reload", action="store_true")
    args, _ = parser.parse_known_args()
    main(args.host, args.port, not args.no_browser, args.reload)
