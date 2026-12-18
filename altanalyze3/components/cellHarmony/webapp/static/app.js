"use strict";

const MAX_SAMPLES = 15;
const APP_ROOT_PATH = normalizeRootPath(window.__APP_ROOT_PATH__ || "");
let registry = window.__REFERENCE_REGISTRY__ || { species: [] };
let sampleCount = 0;
let pollTimer = null;
let jobSessionGeneration = 0;
let uploadSubmissionInFlight = false;
let uploadSelectionDirty = false;
let stopSubmissionInFlight = false;
let browserPresenceJobId = "";
let browserPresenceTimer = null;
let browserPresenceSequence = 0;
const browserPresenceClientId = initializeBrowserPresenceClientId();
const statusLoads = new Map();
let jobStatusRequest = 0;
let appliedJobStatusRequest = 0;
const VISUALIZATION_PANELS = ["viz1", "viz2"];
const VISUALIZATION_DEFAULT_MODE = {
  viz1: "cluster",
  viz2: "expression_umap",
};
let currentAnalysisMode = "supervised";
let currentAnalysisLayers = null;
let activeAnalysisLayer = "";
let clusterAssociationsAvailable = false;
let currentBiomarkerStates = [];
let currentBiomarkersAvailable = false;

let panelPlotData = {
  viz1: null,
  viz2: null,
};
// Retain recent completed plot responses, with a conservative estimate of parsed
// JS memory. Keys include the complete request URL and the active result identity.
class ExplorePayloadCache {
  constructor(maxBytes = 384 * 1024 * 1024, maxEntries = 8, ttlMs = 300000, clock = () => performance.now()) {
    Object.assign(this, {maxBytes, maxEntries, ttlMs, clock});
    this.entries = new Map();
    this.pending = new Map();
    this.bytes = 0;
    this.generation = 0;
    this.identity = "";
  }
  clear() {
    this.generation += 1;
    for (const entry of this.pending.values()) entry.controller.abort();
    this.entries.clear(); this.pending.clear(); this.bytes = 0;
    this.onClear?.();
  }
  setIdentity(identity) {
    if (identity !== this.identity) {this.clear(); this.identity = identity;}
  }
  drop(key) {
    const entry = this.entries.get(key);
    if (entry) {this.bytes -= entry.bytes; this.entries.delete(key);}
  }
  get(key) {
    const now = this.clock();
    for (const [name, entry] of this.entries) if (now - entry.created >= this.ttlMs) this.drop(name);
    const entry = this.entries.get(key);
    if (!entry) return null;
    this.entries.delete(key); this.entries.set(key, entry);
    return entry.payload;
  }
  put(key, payload, bytes) {
    this.drop(key);
    if (bytes > this.maxBytes || this.maxEntries <= 0 || this.ttlMs <= 0) return;
    while (this.entries.size && (this.bytes + bytes > this.maxBytes || this.entries.size >= this.maxEntries)) {
      this.drop(this.entries.keys().next().value);
    }
    this.entries.set(key, {payload, bytes, created: this.clock()}); this.bytes += bytes;
  }
  async fetch(url, onPending = () => {}) {
    const cached = this.get(url);
    if (cached) return cached;
    if (this.pending.has(url)) return this.pending.get(url).request;
    const generation = this.generation;
    const controller = new AbortController();
    const request = (async () => {
      for (;;) {
        if (generation !== this.generation) throw new Error("Visualization changed.");
        const response = await fetch(url, {signal: controller.signal});
        const text = await response.text();
        if (generation !== this.generation) throw new Error("Visualization changed.");
        let payload;
        try {payload = text ? JSON.parse(text) : {};}
        catch (_) {throw new Error(text.trim() || `HTTP ${response.status}`);}
        if (!response.ok) throw new Error(payload.detail || "Visualization unavailable.");
        if (response.status === 202) {
          onPending(payload.detail || "Preparing visualization…");
          await new Promise(resolve => setTimeout(resolve, 1000));
          continue;
        }
        if (generation === this.generation) this.put(url, payload, text.length * 4);
        return payload;
      }
    })();
    const entry = {request, controller};
    this.pending.set(url, entry);
    try {return await request;}
    finally {if (this.pending.get(url) === entry) this.pending.delete(url);}
  }
}
const explorePayloadCache = new ExplorePayloadCache();
const exploreMetadataCache = new ExplorePayloadCache(8 * 1024 * 1024, 24);
explorePayloadCache.onClear = () => {
  exploreMetadataCache.clear();
  loadedGeneSuggestionsSignature = "";
  loadedDisplayFiltersJobId = null;
  plotVariablesCache = null;
  featureAnnotationCache.clear();
  disposeMarkerHeatmapViews();
  disposePanelFigures();
  resetExploreResultsReadiness();
  replicateStates = null;
  loadedResultsJobId = null;
  panelPlotData = {viz1: null, viz2: null};
  ++savedComparisonSelectionRequest;
  ++differentialVisualizationRequest;
  differentialPayloadCache.clear();
  currentDifferentialState = null;
  resetDifferentialResults();
  currentDifferentialInteraction = null;
  delete crossPathwayContexts.marker;
  delete crossPathwayContexts.differential;
  clearChatOutput(true);
  VISUALIZATION_PANELS.forEach(panel => {
    panelVisualizationRequest[panel] += 1;
    resetVisualizationSurface(panel);
    setPanelSummary(panel, "");
  });
};
const panelVisualizationRequest = {viz1: 0, viz2: 0};
let loadedResultsJobId = null;
let loadedGeneSuggestionsSignature = "";
let loadedDisplayFiltersJobId = null;
let exploreWarmupJobId = null;
let exploreWarmupPromise = null;
let exploreResultsReadyJobId = null;
let exploreResultsPendingJobId = null;
let exploreResultsReadyPromise = null;
let exploreAutoOpenPendingJobId = null;
let currentDisplayFiltersMeta = null;
let currentJobStatus = "";
let qcSubmissionJobId = "";
let previousJobStatus = "";
let currentJobSpecies = "";
let currentJobReference = "";
let referenceRerunPending = false;
let restoringSavedSession = Boolean(new URLSearchParams(window.location.search).get("job_id"));
const markerHeatmapRenderTokens = {};
const markerHeatmapViews = new Map();
const retainedPanelFigures = new Map();
let retainedFigureSerial = 0;
let currentMarkerAnalysis = null;
let currentMarkerAnalysisByModality = { rna: null };
let currentFastCommAnalysis = null;
let currentModalitiesState = { default: "rna", available: [{ id: "rna", label: "RNA", feature_label: "gene", example_feature: "MPO" }] };
let currentDifferentialState = null;
let differentialVisualizationRequest = 0;
let differentialDetailRequest = 0;
let currentDifferentialGene = "";
let currentDifferentialPopulation = "";
let currentDifferentialInteraction = null;
let currentDifferentialFeatureRole = "ligand";
let differentialCy = null;
// Differential gene filter. One typed gene restricts every view of the Differential
// Explorer to that gene and to the genes it interacts with in the selected cell state.
// `differentialNetworkAdjacencyCache` holds one adjacency map per (job, cell state), so
// switching between Heatmap, Volcano, Network and GO Terms costs one network fetch.
let currentDifferentialGeneFilter = "";
const differentialPayloadCache = new ExplorePayloadCache(32 * 1024 * 1024, 8);
const differentialNetworkAdjacencyCache = new ExplorePayloadCache(8 * 1024 * 1024, 8);
const differentialNetworkRequests = new Map();
let expressionCyByPanel = {
  viz1: null,
  viz2: null,
};
let lastDownloadArtifactSignature = "";
let svg2PdfLoaderPromise = null;
let cytoscapeSvgLoaderPromise = null;
const BASE_VISUALIZATION_MODES = [
  { value: "cluster", label: "UMAP cell types" },
  { value: "relative", label: "UMAP mapped-cell density" },
  { value: "frequency", label: "Cell frequency" },
  { value: "expression_umap", label: "UMAP" },
  { value: "violin", label: "Violin" },
  { value: "dotplot", label: "DotPlot" },
  { value: "combplot", label: "CombPlot" },
];

// DotPlot and CombPlot take a list of genes rather than one symbol, so they show
// the gene-set box instead of the single-molecule input.
const GENE_SET_MODES = new Set(["dotplot", "combplot"]);

// The backend scopes this catalog to the source study. Original feature IDs stay
// in plot coordinates, requests and click handlers; only presentation is expanded.
const featureAnnotationCache = new Map();
async function ensureFeatureAnnotations(jobId) {
  if (!jobId || featureAnnotationCache.has(jobId)) return;
  const generation = explorePayloadCache.generation;
  try {
    // The shared metadata cache scopes in-flight requests to the current result
    // generation. A rerun must not wait for annotations from its old source.
    const data = await exploreMetadataCache.fetch(apiPath(`/jobs/${jobId}/feature-annotations?modality=metabolite`));
    if (generation === explorePayloadCache.generation && jobId === getResultsJobId()) featureAnnotationCache.set(jobId, data);
  } catch (error) { console.warn("Feature source annotations unavailable", error); }
}
function featureAnnotation(feature, modality) {
  if (!String(modality || "").toLowerCase().startsWith("metabolite")) return null;
  return featureAnnotationCache.get(getResultsJobId())?.[String(feature)] || null;
}
function featureDisplayName(feature, modality) {
  return featureAnnotation(feature, modality)?.label || String(feature);
}
function featurePlotTitle(feature, modality) {
  const info = featureAnnotation(feature, modality);
  return info ? `${feature}<br>m/z ${info.mz} · ${info.assay}<br>RT ${info.rt_min} min` : String(feature);
}
function featureHover(feature, modality) {
  const escape = value => String(value).replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
  const info = featureAnnotation(feature, modality);
  if (!info) return escape(feature);
  return `${escape(info.label)}<br>${escape(info.status)} · ${escape(info.source)}<br>${escape(info.source_cell)} · DOI ${escape(info.doi)}`
    + (info.formula ? `<br>Source formula: ${escape(info.formula)}` : "");
}
function differentialFeatureModality() {
  return currentDifferentialState?.config?.modality || currentDifferentialState?.modality || "rna";
}

// The Coordinates entry that means "not an embedding: use two obs columns".
const OBS_AXES_KEY = "__obs__";
// Panels that draw one point per cell on an embedding. Each takes the X and Y
// coordinate pair. "frequency" and "violin" plot no embedding, so they are out.
const UMAP_COORD_MODES = new Set(["cluster", "relative", "expression_umap"]);
const PAIRED_COLOR_STOPS = [
  [0.0, [0.6509804129600525, 0.8078431487083435, 0.8901960849761963]],
  [0.09090909090909091, [0.12156862765550613, 0.47058823704719543, 0.7058823704719543]],
  [0.18181818181818182, [0.6980392336845398, 0.8745098114013672, 0.5411764979362488]],
  [0.2727272727272727, [0.20000000298023224, 0.6274510025978088, 0.1725490242242813]],
  [0.36363636363636365, [0.9843137264251709, 0.6039215922355652, 0.6000000238418579]],
  [0.45454545454545453, [0.8901960849761963, 0.10196078568696976, 0.10980392247438431]],
  [0.5454545454545454, [0.9921568632125854, 0.7490196228027344, 0.43529412150382996]],
  [0.6363636363636364, [1.0, 0.49803921580314636, 0.0]],
  [0.7272727272727273, [0.7921568751335144, 0.6980392336845398, 0.8392156958580017]],
  [0.8181818181818182, [0.4156862795352936, 0.239215686917305, 0.6039215922355652]],
  [0.9090909090909091, [1.0, 1.0, 0.6000000238418579]],
  [1.0, [0.6941176652908325, 0.3490196168422699, 0.1568627506494522]],
];

function normalizeRootPath(rootPath) {
  const value = String(rootPath || "").trim();
  if (!value || value === "/") {
    return "";
  }
  return `/${value.replace(/^\/+|\/+$/g, "")}`;
}

function withRootPath(path) {
  if (!path) {
    return APP_ROOT_PATH || "/";
  }
  if (/^https?:\/\//i.test(path)) {
    return path;
  }
  const normalizedPath = path.startsWith("/") ? path : `/${path}`;
  return `${APP_ROOT_PATH}${normalizedPath}`;
}

function getResultsJobId() {
  return String(document.getElementById("results-job-id")?.value || "").trim();
}

function areExploreResultsReady(jobId = getResultsJobId()) {
  const normalizedJobId = String(jobId || "").trim();
  return Boolean(normalizedJobId) && exploreResultsReadyJobId === normalizedJobId;
}

function resetExploreResultsReadiness(jobId = null) {
  const normalizedJobId = String(jobId || "").trim();
  if (!normalizedJobId || exploreResultsReadyJobId === normalizedJobId) {
    exploreResultsReadyJobId = null;
  }
  if (!normalizedJobId || exploreResultsPendingJobId === normalizedJobId) {
    exploreResultsPendingJobId = null;
  }
  if (!normalizedJobId || exploreWarmupJobId === normalizedJobId) {
    exploreWarmupJobId = null;
    exploreWarmupPromise = null;
  }
  if (!normalizedJobId || exploreAutoOpenPendingJobId === normalizedJobId) {
    exploreAutoOpenPendingJobId = null;
  }
  exploreResultsReadyPromise = null;
}

async function ensureExploreResultsReady(jobId, statusData = null) {
  const normalizedJobId = String(jobId || "").trim();
  const generation = explorePayloadCache.generation;
  const isCurrent = () => generation === explorePayloadCache.generation && getResultsJobId() === normalizedJobId;
  if (!normalizedJobId) {
    return false;
  }
  if (areExploreResultsReady(normalizedJobId)) {
    return true;
  }
  if (exploreResultsReadyPromise && exploreResultsPendingJobId === normalizedJobId) {
    return exploreResultsReadyPromise;
  }

  exploreResultsPendingJobId = normalizedJobId;
  exploreResultsReadyJobId = null;
  updateWorkflowPanels(referenceRerunPending ? "uploaded" : currentJobStatus);

  const readinessPromise = (async () => {
    await Promise.all([populateDownloadLinks(normalizedJobId, statusData),
      loadGeneSuggestions(normalizedJobId), loadDisplayFilters(normalizedJobId)]);
    if (!isCurrent()) return false;
    await warmExploreResults(normalizedJobId);
    if (!isCurrent()) {
      return false;
    }
    exploreResultsReadyJobId = normalizedJobId;
    exploreResultsPendingJobId = null;
    void loadChatExamples(normalizedJobId);
    updateWorkflowPanels(referenceRerunPending ? "uploaded" : currentJobStatus);
    if (!referenceRerunPending && statusData) {
      document.getElementById("qc-cell-status").textContent = buildQcCellSummary(statusData);
    }
    setResultMode(
      currentDifferentialState && currentDifferentialState.status === "completed"
        ? "differential"
        : "baseline"
    );
    if (
      exploreAutoOpenPendingJobId === normalizedJobId &&
      currentJobStatus === "completed" &&
      !referenceRerunPending &&
      activeExplorerTab === "run"
    ) {
      setExplorerTab("explore");
    } else {
      syncExplorerWorkspace(activeExplorerTab);
    }
    if (exploreAutoOpenPendingJobId === normalizedJobId) {
      exploreAutoOpenPendingJobId = null;
    }
    return true;
  })().catch((error) => {
    if (!isCurrent()) return false;
    if (exploreResultsPendingJobId === normalizedJobId) {
      exploreResultsPendingJobId = null;
    }
    updateWorkflowPanels(referenceRerunPending ? "uploaded" : currentJobStatus);
    document.getElementById("qc-cell-status").textContent =
      `Unable to load expression results: ${error.message || error}. Reload to retry.`;
    const tab = document.querySelector('.workspace-tab-btn[data-tab="explore"]');
    if (tab) {
      tab.textContent = "Explore (unavailable)";
      tab.setAttribute("aria-busy", "false");
    }
    throw error;
  }).finally(() => {
    if (exploreResultsReadyPromise === readinessPromise) {
      exploreResultsReadyPromise = null;
    }
  });

  exploreResultsReadyPromise = readinessPromise;
  return readinessPromise;
}

function apiPath(path) {
  if (!path) {
    return withRootPath("/api");
  }
  if (path === "/api" || path.startsWith("/api/")) {
    return withRootPath(path);
  }
  const normalizedPath = path.startsWith("/") ? path : `/${path}`;
  return withRootPath(`/api${normalizedPath}`);
}

let jsPdfLoaderPromise = null;

function loadExternalScript(src) {
  return new Promise((resolve, reject) => {
    const existing = Array.from(document.scripts).find((script) => script.src === src);
    if (existing) {
      if (existing.dataset.loaded === "true") {
        resolve();
        return;
      }
      existing.addEventListener("load", () => resolve(), { once: true });
      existing.addEventListener("error", () => reject(new Error(`Failed to load ${src}`)), { once: true });
      return;
    }
    const script = document.createElement("script");
    script.src = src;
    script.async = true;
    script.crossOrigin = "anonymous";
    script.addEventListener("load", () => {
      script.dataset.loaded = "true";
      resolve();
    }, { once: true });
    script.addEventListener("error", () => {
      script.remove();
      reject(new Error(`Failed to load ${src}`));
    }, { once: true });
    document.head.appendChild(script);
  });
}

async function ensureJsPdfLoaded() {
  if (window.jspdf && window.jspdf.jsPDF) {
    return window.jspdf.jsPDF;
  }
  if (!jsPdfLoaderPromise) {
    jsPdfLoaderPromise = (async () => {
      const sources = [
        "https://cdn.jsdelivr.net/npm/jspdf@2.5.1/dist/jspdf.umd.min.js",
        "https://unpkg.com/jspdf@2.5.1/dist/jspdf.umd.min.js",
      ];
      let lastError = null;
      for (const source of sources) {
        try {
          await loadExternalScript(source);
          if (window.jspdf && window.jspdf.jsPDF) {
            return window.jspdf.jsPDF;
          }
        } catch (err) {
          lastError = err;
        }
      }
      throw lastError || new Error("Unable to load jsPDF.");
    })().catch(error => {jsPdfLoaderPromise = null; throw error;});
  }
  return jsPdfLoaderPromise;
}

async function ensureSvg2PdfLoaded() {
  const JsPdf = await ensureJsPdfLoaded();
  if (JsPdf && JsPdf.API && typeof JsPdf.API.svg === "function") {
    return;
  }
  if (!svg2PdfLoaderPromise) {
    svg2PdfLoaderPromise = (async () => {
      const sources = [
        "https://cdn.jsdelivr.net/npm/svg2pdf.js@2.5.0/dist/svg2pdf.umd.min.js",
        "https://unpkg.com/svg2pdf.js@2.5.0/dist/svg2pdf.umd.min.js",
      ];
      let lastError = null;
      for (const source of sources) {
        try {
          await loadExternalScript(source);
          if (JsPdf && JsPdf.API && typeof JsPdf.API.svg === "function") {
            return;
          }
        } catch (err) {
          lastError = err;
        }
      }
      throw lastError || new Error("Unable to load svg2pdf.js.");
    })().catch(error => {svg2PdfLoaderPromise = null; throw error;});
  }
  await svg2PdfLoaderPromise;
}

async function ensureCytoscapeSvgLoaded() {
  const ready = () => window.cytoscape && typeof window.cytoscape("core", "svg") === "function";
  if (ready()) {
    return;
  }
  if (!cytoscapeSvgLoaderPromise) {
    cytoscapeSvgLoaderPromise = (async () => {
      const sources = [
        "https://cdn.jsdelivr.net/npm/cytoscape-svg@0.4.0/cytoscape-svg.js",
        "https://unpkg.com/cytoscape-svg@0.4.0/cytoscape-svg.js",
      ];
      let lastError = null;
      for (const source of sources) {
        try {
          await loadExternalScript(source);
          if (window.cytoscapeSvg && window.cytoscape) {
            window.cytoscapeSvg(window.cytoscape);
          }
          if (ready()) {
            return;
          }
        } catch (err) {
          lastError = err;
        }
      }
      throw lastError || new Error("Unable to load the Cytoscape SVG exporter.");
    })().catch(error => {cytoscapeSvgLoaderPromise = null; throw error;});
  }
  await cytoscapeSvgLoaderPromise;
}

function slugifyFilenamePart(value, fallback = "plot") {
  const text = String(value || "")
    .trim()
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, "_")
    .replace(/^_+|_+$/g, "");
  return text || fallback;
}

function buildPdfFilename(parts, fallback = "plot") {
  const tokens = (parts || [])
    .map((part) => slugifyFilenamePart(part, ""))
    .filter(Boolean);
  return `${tokens.length ? tokens.join("_") : fallback}.pdf`;
}

function getImageDimensions(dataUrl) {
  return new Promise((resolve, reject) => {
    const image = new Image();
    image.onload = () => {
      resolve({
        width: image.naturalWidth || image.width || 1,
        height: image.naturalHeight || image.height || 1,
      });
    };
    image.onerror = () => reject(new Error("Unable to read the exported image."));
    image.src = dataUrl;
  });
}

async function saveImageDataUrlAsPdf(dataUrl, filename) {
  const JsPdf = await ensureJsPdfLoaded();
  const { width, height } = await getImageDimensions(dataUrl);
  const orientation = width >= height ? "landscape" : "portrait";
  const pdf = new JsPdf({
    orientation,
    unit: "pt",
    format: "a4",
    compress: true,
  });
  const pageWidth = pdf.internal.pageSize.getWidth();
  const pageHeight = pdf.internal.pageSize.getHeight();
  const margin = 18;
  const availableWidth = pageWidth - margin * 2;
  const availableHeight = pageHeight - margin * 2;
  const scale = Math.min(availableWidth / width, availableHeight / height, 1);
  const renderWidth = width * scale;
  const renderHeight = height * scale;
  const x = (pageWidth - renderWidth) / 2;
  const y = (pageHeight - renderHeight) / 2;
  pdf.addImage(dataUrl, "PNG", x, y, renderWidth, renderHeight, undefined, "FAST");
  pdf.save(filename);
}

function decodeSvgPayload(svgPayload) {
  const raw = String(svgPayload || "");
  if (raw.startsWith("data:image/svg+xml;base64,")) {
    return window.atob(raw.split(",")[1] || "");
  }
  if (raw.startsWith("data:image/svg+xml")) {
    return decodeURIComponent(raw.slice(raw.indexOf(",") + 1));
  }
  return raw;
}

function getSvgIntrinsicSize(svgElement) {
  const parseLength = (value) => {
    const text = String(value || "").trim();
    if (!text) {
      return null;
    }
    const numeric = Number.parseFloat(text.replace(/px$/i, ""));
    return Number.isFinite(numeric) ? numeric : null;
  };
  const width = parseLength(svgElement.getAttribute("width"));
  const height = parseLength(svgElement.getAttribute("height"));
  const viewBox = String(svgElement.getAttribute("viewBox") || "")
    .trim()
    .split(/[\s,]+/)
    .map((token) => Number.parseFloat(token));
  if (viewBox.length === 4 && Number.isFinite(viewBox[2]) && Number.isFinite(viewBox[3]) && viewBox[2] > 0 && viewBox[3] > 0) {
    return {
      width: width || viewBox[2],
      height: height || viewBox[3],
    };
  }
  return {
    width: width || 960,
    height: height || 640,
  };
}

async function saveSvgMarkupAsPdf(svgMarkup, filename, caption = "") {
  const JsPdf = await ensureJsPdfLoaded();
  await ensureSvg2PdfLoaded();
  const parser = new DOMParser();
  const documentSvg = parser.parseFromString(svgMarkup, "image/svg+xml").documentElement;
  if (!documentSvg || String(documentSvg.nodeName || "").toLowerCase() !== "svg") {
    throw new Error("The current plot could not be converted to SVG.");
  }
  documentSvg.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  documentSvg.setAttribute("xmlns:xlink", "http://www.w3.org/1999/xlink");
  const { width, height } = getSvgIntrinsicSize(documentSvg);
  const orientation = width >= height ? "landscape" : "portrait";
  const pdf = new JsPdf({
    orientation,
    unit: "pt",
    format: "a4",
    compress: true,
  });
  const pageWidth = pdf.internal.pageSize.getWidth();
  const pageHeight = pdf.internal.pageSize.getHeight();
  const margin = 18;
  const availableWidth = pageWidth - margin * 2;
  pdf.setFontSize(9);
  const captionLines = caption ? pdf.splitTextToSize(caption.replaceAll("→", "->"), availableWidth) : [];
  const captionGap = 12;
  const captionHeight = captionLines.length ? captionLines.length * 11 + captionGap + 12 : 0;
  if (captionLines.length) pdf.text(captionLines, margin, pageHeight - margin - captionHeight + captionGap + 9);
  const availableHeight = pageHeight - margin * 2 - captionHeight;
  const scale = Math.min(availableWidth / width, availableHeight / height, 1);
  const renderWidth = width * scale;
  const renderHeight = height * scale;
  const x = (pageWidth - renderWidth) / 2;
  const y = margin + (availableHeight - renderHeight) / 2;
  // svg2pdf reads the SVG viewport, not the width/height options below. Keep
  // the original coordinate system while fitting the whole graph on the page.
  if (!documentSvg.hasAttribute("viewBox")) documentSvg.setAttribute("viewBox", `0 0 ${width} ${height}`);
  documentSvg.setAttribute("width", String(renderWidth));
  documentSvg.setAttribute("height", String(renderHeight));
  await pdf.svg(documentSvg, {
    x,
    y,
    width: renderWidth,
    height: renderHeight,
  });
  pdf.save(filename);
}

async function exportPlotlyElementToPdf(elementOrId, filename) {
  const element = typeof elementOrId === "string" ? document.getElementById(elementOrId) : elementOrId;
  if (!element || !element.data || !element.layout) {
    throw new Error("The current Plotly view is not available.");
  }
  const width = Math.max(Math.round(element.clientWidth || 960), 720);
  const height = Math.max(Math.round(element.clientHeight || 640), 480);
  const dataUrl = await Plotly.toImage(element, {
    format: "png",
    width,
    height,
    scale: 2,
  });
  await saveImageDataUrlAsPdf(dataUrl, filename);
}

async function exportCytoscapeToPdf(cy, filename) {
  if (!cy) {
    throw new Error("The current network view is not available.");
  }
  const dataUrl = cy.png({
    full: true,
    scale: 2,
    bg: "#ffffff",
  });
  await saveImageDataUrlAsPdf(dataUrl, filename);
}

async function exportPlotlyElementToVectorPdf(elementOrId, filename) {
  const element = typeof elementOrId === "string" ? document.getElementById(elementOrId) : elementOrId;
  if (!element || !element.data || !element.layout) {
    throw new Error("The current Plotly view is not available.");
  }
  const width = Math.max(
    Math.round(element.clientWidth || element.offsetWidth || element.layout?.width || 960),
    720,
  );
  const height = Math.max(
    Math.round(element.clientHeight || element.offsetHeight || element.layout?.height || 640) + 24,
    520,
  );
  const svgPayload = await Plotly.toImage(element, {
    format: "svg",
    width,
    height,
    scale: 1,
  });
  const svgMarkup = decodeSvgPayload(svgPayload);
  if (!svgMarkup) {
    throw new Error("The current Plotly view could not be exported.");
  }
  await saveSvgMarkupAsPdf(svgMarkup, filename);
}

async function exportCytoscapeToVectorPdf(cy, filename) {
  if (!cy) {
    throw new Error("The current network view is not available.");
  }
  await ensureCytoscapeSvgLoaded();
  if (typeof cy.svg !== "function") {
    throw new Error("The Cytoscape SVG exporter is not available.");
  }
  const svgMarkup = cy.svg({
    full: false,
    scale: 1,
    bg: "#ffffff",
  });
  await saveSvgMarkupAsPdf(svgMarkup, filename);
}

function showDownloadError(error) {
  const message = error && error.message ? error.message : "Unable to export the current plot.";
  window.alert(message);
}

function interpolatePairedColor(t) {
  const value = Math.max(0, Math.min(1, Number(t) || 0));
  for (let index = 1; index < PAIRED_COLOR_STOPS.length; index += 1) {
    const [rightPos, rightRgb] = PAIRED_COLOR_STOPS[index];
    const [leftPos, leftRgb] = PAIRED_COLOR_STOPS[index - 1];
    if (value <= rightPos || index === PAIRED_COLOR_STOPS.length - 1) {
      const span = Math.max(rightPos - leftPos, 1e-9);
      const ratio = Math.max(0, Math.min(1, (value - leftPos) / span));
      const rgb = leftRgb.map((channel, channelIndex) => {
        return channel + (rightRgb[channelIndex] - channel) * ratio;
      });
      return `rgb(${rgb.map((channel) => Math.round(channel * 255)).join(",")})`;
    }
  }
  const fallback = PAIRED_COLOR_STOPS[PAIRED_COLOR_STOPS.length - 1][1];
  return `rgb(${fallback.map((channel) => Math.round(channel * 255)).join(",")})`;
}

function customShuffleIndices(indices) {
  const shuffled = [];
  indices.forEach((value, index) => {
    if (!shuffled.includes(value)) {
      shuffled.push(value);
    }
    const fromEnd = indices[indices.length - 1 - index] ?? indices[indices.length - 1];
    if (!shuffled.includes(fromEnd)) {
      shuffled.push(fromEnd);
    }
    const fromMiddle = indices[Math.floor((index + indices.length) / 2)] ?? indices[indices.length - 1];
    if (!shuffled.includes(fromMiddle)) {
      shuffled.push(fromMiddle);
    }
  });
  return shuffled;
}

function seededShuffle(items, seed = 0) {
  let state = (seed >>> 0) || 1;
  const nextRand = () => {
    state = (1664525 * state + 1013904223) >>> 0;
    return state / 4294967296;
  };
  const values = [...items];
  for (let index = values.length - 1; index > 0; index -= 1) {
    const swapIndex = Math.floor(nextRand() * (index + 1));
    [values[index], values[swapIndex]] = [values[swapIndex], values[index]];
  }
  return values;
}

function buildReferencePreviewColorMap(populations) {
  const ordered = [...populations];
  if (ordered.length <= 4) {
    const base = ["#ff0000", "#0000ff", "#ffff00", "#00aa00", "#ffffff", "#000000", "#ff00ff"];
    return new Map(ordered.map((population, index) => [population, base[index % base.length]]));
  }

  const indices = seededShuffle(customShuffleIndices(ordered.map((_, index) => index)), 0);
  const colors = indices.map((index) => {
    const denominator = Math.max(ordered.length - 1, 1);
    return interpolatePairedColor(index / denominator);
  });
  return new Map(ordered.map((population, index) => [population, colors[index]]));
}

function buildStableUmapPopulationOrder(umapData) {
  const ordered = [];
  const seen = new Set();
  const appendPopulation = (population) => {
    const label = String(population || "").trim();
    if (!label || seen.has(label)) {
      return;
    }
    seen.add(label);
    ordered.push(label);
  };

  (umapData?.population_order || []).forEach(appendPopulation);
  (umapData?.reference || []).forEach((point) => appendPopulation(point.population));
  (umapData?.query || []).forEach((point) => appendPopulation(point.population));
  return ordered;
}

function buildPlotPopulationColors(payload) {
  return payload.population_colors ? new Map(Object.entries(payload.population_colors))
    : buildReferencePreviewColorMap(buildStableUmapPopulationOrder(payload));
}

function networkEdgeColor(edge) {
  const interactionType = String(edge?.data("interaction_type") || "").toLowerCase();
  if (interactionType.includes("transcription")) {
    return "#ef4444";
  }
  if (interactionType.includes("tbar")) {
    return "#60a5fa";
  }
  return "#9ca3af";
}

function networkEdgeArrowShape(edge) {
  const interactionType = String(edge?.data("interaction_type") || "").toLowerCase();
  if (interactionType.includes("tbar")) {
    return "tee";
  }
  return "triangle";
}

function panelElementId(panelKey, suffix) {
  return `${panelKey}-${suffix}`;
}

function panelPlotId(panelKey) {
  return panelElementId(panelKey, "plot");
}

function getPanelSelectValue(panelKey, suffix) {
  return String(document.getElementById(panelElementId(panelKey, suffix))?.value || "").trim();
}

function setPanelSummary(panelKey, text) {
  const summary = document.getElementById(panelElementId(panelKey, "filter-summary"));
  if (summary) {
    summary.textContent = String(text || "");
  }
}

// Retain completed SVG views in place, bounded independently of JSON responses.
// The byte estimate includes 1 KiB per point plus a fixed renderer allowance;
// this is a retention budget, not a measurement of the browser's total heap.
function removePanelFigure(key) {
  const entry = retainedPanelFigures.get(key);
  if (!entry) return;
  clearTimeout(entry.timer);
  try {Plotly.purge(entry.plot);} catch (_) {}
  entry.plot.remove(); retainedPanelFigures.delete(key);
}
function disposePanelFigures() {
  for (const key of [...retainedPanelFigures.keys()]) removePanelFigure(key);
  VISUALIZATION_PANELS.forEach(panel => {
    const plot = document.getElementById(panelPlotId(panel));
    if (plot) plot._reusableFigure = null;
  });
}
function parkPanelFigure(panelKey) {
  const plot = document.getElementById(panelPlotId(panelKey));
  const entry = plot?._reusableFigure;
  if (!entry || !plot.querySelector(".main-svg")) return;
  const budget = 192 * 1024 * 1024;
  if (entry.bytes > budget) {plot._reusableFigure = null; return;}
  removePanelFigure(entry.key);
  let bytes = [...retainedPanelFigures.values()].reduce((sum, item) => sum + item.bytes, 0);
  while (retainedPanelFigures.size && (retainedPanelFigures.size >= 2 || bytes + entry.bytes > budget)) {
    const key = retainedPanelFigures.keys().next().value;
    bytes -= retainedPanelFigures.get(key).bytes; removePanelFigure(key);
  }
  // Leave the existing Plotly DOM attached; moving it discards expensive state.
  entry.width = plot.clientWidth;
  plot.id = `${panelKey}-retained-${++retainedFigureSerial}`;
  plot.classList.add("hidden");
  const replacement = document.createElement("div");
  replacement.id = panelPlotId(panelKey); replacement.className = "plot-area";
  plot.after(replacement);
  entry.plot = plot;
  entry.timer = setTimeout(() => removePanelFigure(entry.key), 300000);
  retainedPanelFigures.set(entry.key, entry);
}
function restorePanelFigure(panelKey, key) {
  const plot = document.getElementById(panelPlotId(panelKey));
  if (plot?._reusableFigure?.key === key) return true;
  const entry = retainedPanelFigures.get(key);
  if (!entry) return false;
  clearTimeout(entry.timer); retainedPanelFigures.delete(key);
  parkPanelFigure(panelKey);
  const placeholder = document.getElementById(panelPlotId(panelKey));
  releaseVisualizationResources(panelKey, placeholder);
  placeholder?.remove();
  entry.plot.id = panelPlotId(panelKey); entry.plot.classList.remove("hidden");
  if (entry.width !== entry.plot.clientWidth) Plotly.Plots.resize(entry.plot);
  return true;
}

function releaseVisualizationResources(panelKey, plot) {
  const cy = expressionCyByPanel[panelKey];
  if (cy) {
    try {cy.destroy();} catch (error) {console.warn("Network cleanup failed", error);}
    expressionCyByPanel[panelKey] = null;
  }
  try {plot?._integratedDispose?.();} catch (error) {console.warn("Integrated view cleanup failed", error);}
  if (plot) {
    delete plot._integratedDispose;
    delete plot._integratedResize;
    delete plot._integratedPdf;
  }
  try {Plotly.purge(plot);} catch (_) {}
}

function resetVisualizationSurface(panelKey) {
  document.getElementById(`${panelPlotId(panelKey)}-communication-legend`)?.remove();
  parkPanelFigure(panelKey);
  hideMarkerHeatmapView(panelKey);
  markerHeatmapRenderTokens[panelKey] = null;
  const plot = document.getElementById(panelPlotId(panelKey));
  if (!plot) {
    return;
  }
  plot.classList.remove("hidden");
  releaseVisualizationResources(panelKey, plot);
  plot.classList.remove("integrated-view");
  plot.innerHTML = "";
  plot.style.height = "";
  plot.style.minHeight = "";
  plot.style.overflowX = "";
}

function selectedReferenceConfig() {
  const species = document.getElementById("species-select")?.value;
  const reference = document.getElementById("reference-select")?.value;
  const speciesEntry = (registry.species || []).find((entry) => String(entry.id || "") === String(species || ""));
  if (!speciesEntry) {
    return null;
  }
  return (speciesEntry.references || []).find((entry) => String(entry.id || "") === String(reference || "")) || null;
}

function normalizeModalityId(value, fallback = "rna") {
  const raw = String(value || "").trim().toLowerCase();
  if (!raw || raw === "none") {
    return fallback;
  }
  if (raw === "lipids") {
    return "lipids";
  }
  if (raw === "lipid" || raw === "lipid_aml" || raw === "aml_lipid" || raw === "rna2lipid_aml") {
    return "lipid";
  }
  if (raw === "metabolite" || raw === "metabolites" || raw === "rna2metabolite") {
    return "metabolite";
  }
  if (raw === "grn" || raw === "grns" || raw === "regulon" || raw === "regulons" || raw === "gene_regulatory_network" || raw === "rna2grn" || raw === "grn_edges" || raw === "tf_edges") {
    return "grn";
  }
  if (["grn_tf", "tf_activity", "regulator_activity"].includes(raw)) return "grn_tf";
  if (raw === "adts" || raw === "cite" || raw === "cite-seq" || raw === "citeseq") {
    return "adt";
  }
  if (raw === "cell communication" || raw === "communication" || raw === "fastcomm" || raw === "fastcomm_network") {
    return "cell_communication";
  }
  return raw;
}

function availableModalities() {
  const raw = ((currentModalitiesState || {}).available || []).filter((entry) => entry && entry.id);
  if (!raw.length) {
    return [{ id: "rna", label: "RNA", feature_label: "gene", example_feature: "MPO" }];
  }
  return raw;
}

function modalityDefinition(modalityId) {
  const normalized = normalizeModalityId(modalityId);
  let defaultFeatureLabel = "gene";
  let defaultExample = "MPO";
  if (normalized === "lipids") {
    defaultFeatureLabel = "lipid";
    defaultExample = "PE(O-16:0/22:4)";
  } else if (normalized === "adt") {
    defaultFeatureLabel = "ADT";
    defaultExample = "Hu.CD4";
  } else if (normalized === "metabolite") {
    defaultFeatureLabel = "metabolite";
    defaultExample = "Lactate";
  } else if (normalized === "lipid") {
    defaultFeatureLabel = "lipid";
    defaultExample = "Hex2Cer 18:1;2O/16:0";
  } else if (normalized === "grn_tf") {
    defaultFeatureLabel = "factor";
    defaultExample = "GATA1";
  }
  return availableModalities().find((entry) => normalizeModalityId(entry.id) === normalized)
    || {
      id: normalized,
      label: normalized.toUpperCase(),
      feature_label: defaultFeatureLabel,
      example_feature: defaultExample,
    };
}

function modalityFeatureLabel(modalityId) {
  return String(modalityDefinition(modalityId).feature_label || "gene").trim().toLowerCase();
}

function modalityExampleFeature(modalityId) {
  const normalized = normalizeModalityId(modalityId);
  let fallback = "MPO";
  if (normalized === "lipids") fallback = "PE(O-16:0/22:4)";
  else if (normalized === "adt") fallback = "CD4";
  else if (normalized === "metabolite") fallback = "Lactate";
  else if (normalized === "lipid") fallback = "Hex2Cer 18:1;2O/16:0";
  else if (normalized === "grn") fallback = "GATA1";
  return String(modalityDefinition(modalityId).example_feature || fallback).trim() || fallback;
}

function preferredFeatureForModality(modalityId, features = []) {
  const values = (features || [])
    .map((value) => String(value || "").trim())
    .filter(Boolean);
  if (!values.length) {
    return modalityExampleFeature(modalityId);
  }
  const example = modalityExampleFeature(modalityId);
  if (values.includes(example)) {
    return example;
  }
  return values[0];
}

function updatePanelFeatureInput(panelKey, options = {}) {
  const input = document.getElementById(panelElementId(panelKey, "gene-query"));
  const field = document.getElementById(panelElementId(panelKey, "gene-field"));
  const label = field ? field.querySelector("span") : null;
  const modality = panelModality(panelKey);
  const featureLabel = modalityFeatureLabel(modality);
  const exampleFeature = modalityExampleFeature(modality);
  if (label) {
    label.textContent = `Select ${featureLabel}`;
  }
  if (input) {
    input.placeholder = `e.g. ${exampleFeature}`;
    if (Object.prototype.hasOwnProperty.call(options, "value")) {
      input.value = String(options.value || "");
    }
  }
}

function panelAvailableModalities() {
  // EXPLORE DROPS A MODALITY THAT DECLARES ITSELF UNBROWSABLE.
  //
  // A precomputed bundle sets supports_explore=false for a store held at cell-state
  // granularity, because every cell of a state then carries one identical value and the
  // embedding shows flat patches rather than a gradient. bundle_meta._modalities_block
  // records why. Absent the flag the modality is shown, so nothing that never sets it
  // changes.
  //
  // ONLY THIS LIST IS FILTERED. availableModalities() also backs modalityDefinition(),
  // which resolves a label and feature noun BY ID for panels including the differential
  // one, so filtering there would strip the label off a modality that is still selectable
  // elsewhere.
  return availableModalities().filter((entry) => entry.supports_explore !== false);
}

function panelModality(panelKey) {
  const mode = getPanelSelectValue(panelKey, "mode");
  if (["fastcomm_network", "cluster", "relative", "marker_network"].includes(mode)) {
    return "rna";
  }
  const select = document.getElementById(panelElementId(panelKey, "modality"));
  if (!select || select.classList.contains("hidden")) {
    return "rna";
  }
  // While mode === "fastcomm_network" this select is reused as the fastComm plot-type
  // list. Leaving that mode reads the select before it is refilled, so a stale
  // plot-type id would be treated as a modality and would drop MarkerHeatmap,
  // MarkerNetwork and Cell communication from the plot-type options.
  if (FASTCOMM_PLOT_OPTIONS.some((entry) => entry.id === String(select.value || "").trim().toLowerCase())) {
    return "rna";
  }
  return normalizeModalityId(select.value || "rna");
}

function panelCommunicationDirection(panelKey) {
  const value = String(document.getElementById(panelElementId(panelKey, "modality"))?.value || "incoming").trim().toLowerCase();
  return value === "outgoing" ? "outgoing" : "incoming";
}

const FASTCOMM_PLOT_OPTIONS = [
  { id: "focused_incoming", label: "Focused incoming" },
  { id: "focused_outgoing", label: "Focused outgoing" },
  { id: "cell_state_network", label: "Cell-state network" },
  { id: "lr_dotplot", label: "Ligand-receptor dot plot" },
  { id: "state_heatmap", label: "Cell-state heatmap" },
  { id: "top_table", label: "Top interactions table" },
  { id: "per_sample", label: "Per-sample comparison" },
  { id: "shared_network", label: "Cell-state network, shared layout" },
  { id: "differential_network", label: "Differential network (tested)" },
];

function panelCommunicationPlotType(panelKey) {
  const value = String(document.getElementById(panelElementId(panelKey, "modality"))?.value || "focused_incoming").trim().toLowerCase();
  return FASTCOMM_PLOT_OPTIONS.some((entry) => entry.id === value) ? value : "focused_incoming";
}

function fastCommPlotNeedsPopulation(plotType) {
  return !["cell_state_network", "state_heatmap", "shared_network", "differential_network"].includes(String(plotType || "").trim().toLowerCase());
}

function panelMarkerAnalysis(panelKey) {
  const modality = panelModality(panelKey);
  const byModality = currentMarkerAnalysisByModality || {};
  return byModality[modality] || (modality === "rna" ? currentMarkerAnalysis : null) || null;
}

function markerNetworkPopulations(panelKey) {
  return (((panelMarkerAnalysis(panelKey) || {}).networks) || [])
    .map((entry) => String(entry.population || "").trim())
    .filter((value, index, values) => value && values.indexOf(value) === index);
}

function fastCommAvailable() {
  return Boolean(currentFastCommAnalysis && currentFastCommAnalysis.enabled && currentFastCommAnalysis.status === "completed");
}

function fastCommOffered() {
  // Retain the feature when its analysis failed, so the reason remains visible.
  return fastCommAvailable() || currentFastCommAnalysis?.status === "failed";
}

function fastCommPopulations() {
  const summary = currentFastCommAnalysis?.summary || {};
  const fromSummary = currentFastCommAnalysis?.populations || summary.populations || [];
  if (Array.isArray(fromSummary) && fromSummary.length) {
    const seen = new Set();
    return fromSummary
      .map((value) => String(value || "").trim())
      .filter((value) => {
        if (!value || seen.has(value)) {
          return false;
        }
        seen.add(value);
        return true;
      });
  }
  return [];
}

function markerHeatmapAvailable(panelKey) {
  const markerAnalysis = panelMarkerAnalysis(panelKey);
  if (!markerAnalysis || !markerAnalysis.enabled) {
    return false;
  }
  return Boolean(markerAnalysis.heatmap_tsv || markerAnalysis.heatmap_cache);
}

function panelCellsPerSample(panelKey) {
  const value = Number(document.getElementById(panelElementId(panelKey, "marker-density"))?.value ?? 10);
  return [0, 5, 10, 20, 50].includes(value) ? value : 10;
}

function availableVisualizationModes(panelKey) {
  const modality = panelModality(panelKey);
  const modalityInfo = modalityDefinition(modality);
  const modes = BASE_VISUALIZATION_MODES.filter(mode => mode.value !== "relative" || !["unsupervised", "existing"].includes(currentAnalysisMode));
  if (currentAnalysisMode !== "supervised") {
    const clusters = modes.find(mode=>mode.value==="cluster");
    if (clusters) modes[modes.indexOf(clusters)] = {...clusters,label:currentAnalysisMode === "existing" ? "Cell states (saved layout)" : "UMAP cell states"};
    if (currentAnalysisMode === "existing") {
      const expression = modes.find(mode => mode.value === "expression_umap");
      if (expression) modes[modes.indexOf(expression)] = {...expression, label:"Expression (saved layout)"};
    }
  }
  if (clusterAssociationsAvailable) modes.push({value:"cluster_associations", label:"Cluster associations"});
  if (currentBiomarkersAvailable && !window.__SCALABLE_DISCOVER__) modes.push({value:"goelite_biomarkers",label:"GO-Elite BioMarkers"});
  if (markerHeatmapAvailable(panelKey)) {
    modes.push({ value: "marker_heatmap", label: "MarkerHeatmap" });
  }
  const networkPopulations = markerNetworkPopulations(panelKey);
  if ((currentMarkerAnalysisByModality.rna || currentMarkerAnalysis)?.networks?.length) {
    modes.push({ value: "marker_network", label: "MarkerNetwork" });
  }
  if (fastCommOffered()) {
    modes.push({ value: "fastcomm_network", label: "Cell communication" });
  }
  if (availableModalities().some(m => m.id === "grn")) {
    modes.push({ value: "grn_network", label: "GRN edges" });
  }
  modes.push({value:"integrated_network",label:"Regulatory network"});
  if (crossPathwayContexts.marker?.jobId === getResultsJobId()) modes.push({value:"integrated_cross_pathway",label:"Pathway (cross-modality)"});
  if (["lipid", "lipids", "metabolite"].includes(modality)) modes.push({value:"integrated_pathway",label:"Pathway"});
  return modes;
}

function updateExpressionModeOptions() {
  VISUALIZATION_PANELS.forEach((panelKey) => {
    const modalities = panelAvailableModalities();
    const modeSelect = document.getElementById(panelElementId(panelKey, "mode"));
    const modalityField = document.getElementById(panelElementId(panelKey, "modality-field"));
    const modalitySelect = document.getElementById(panelElementId(panelKey, "modality"));
    const markerPopulationField = document.getElementById(panelElementId(panelKey, "marker-population-field"));
    const markerPopulationSelect = document.getElementById(panelElementId(panelKey, "marker-population"));
    const geneField = document.getElementById(panelElementId(panelKey, "gene-field"));
    if (!modeSelect || !markerPopulationField || !markerPopulationSelect || !geneField || !modalityField || !modalitySelect) {
      return;
    }
    const previousModalityValue = modalitySelect.value;
    const networkPopulations = markerNetworkPopulations(panelKey);
    const fastcommPopulations = fastCommPopulations();
    const modes = availableVisualizationModes(panelKey);
    const currentMode = modeSelect.value;
    modeSelect.innerHTML = "";
    modes.forEach((mode) => {
      const option = document.createElement("option");
      option.value = mode.value;
      option.textContent = mode.label;
      modeSelect.appendChild(option);
    });
    const defaultMode = VISUALIZATION_DEFAULT_MODE[panelKey] || "cluster";
    modeSelect.value = modes.some((mode) => mode.value === currentMode) ? currentMode : defaultMode;
    const mode = modeSelect.value;

    // Gene-set plot types swap the single-molecule input for the paste box, and
    // only the CombPlot carries a per-donor minimum.
    const geneSetField = document.getElementById(panelElementId(panelKey, "geneset-field"));
    const combMinField = document.getElementById(panelElementId(panelKey, "combmin-field"));
    const wantsGeneSet = GENE_SET_MODES.has(mode);
    if (geneSetField) geneSetField.classList.toggle("hidden", !wantsGeneSet);
    const groupByField = document.getElementById(panelElementId(panelKey, "groupby-field"));
    const groupsField = document.getElementById(panelElementId(panelKey, "groups-field"));
    if (groupByField) groupByField.classList.toggle("hidden", !wantsGeneSet);
    if (groupsField) groupsField.classList.toggle("hidden", !wantsGeneSet);
    const combUnitField = document.getElementById(panelElementId(panelKey, "combunit-field"));
    if (combUnitField) combUnitField.classList.toggle("hidden", mode !== "combplot");
    if (combMinField) combMinField.classList.toggle("hidden", mode !== "combplot" || panelCombUnit(panelKey) !== "donor");
    if (wantsGeneSet) geneField.classList.add("hidden");

    // Nathan, 2026-09-01: "all UMAP plots should have the option to change umap
    // coordinates". Every panel that draws cells on an embedding therefore gets
    // the X and Y lists: the cell-type view, "UMAP broad" and the expression
    // UMAP. Colour-by stays with the cell-type view, which is the only one whose
    // colour is a label rather than a measured value.
    const wantsUmapOptions = UMAP_COORD_MODES.has(mode);
    const colorByField = document.getElementById(panelElementId(panelKey, "colorby-field"));
    const coordsField = document.getElementById(panelElementId(panelKey, "coords-field"));
    if (colorByField) colorByField.classList.toggle("hidden", mode !== "cluster");
    if (coordsField) coordsField.classList.toggle("hidden", !wantsUmapOptions);
    if (wantsUmapOptions) refreshUmapOptions(panelKey);
    syncUmapAxisFields(panelKey);
    document.getElementById(panelElementId(panelKey, "association-x-field"))?.classList.toggle("hidden", mode !== "cluster_associations");

    const modalityLabel = modalityField.querySelector("span");
    modalitySelect.innerHTML = "";
    if (mode === "fastcomm_network") {
      // No per-sample table, no Per-sample option (status: fastcomm_analysis.per_sample_available).
      const fastCommOptions = FASTCOMM_PLOT_OPTIONS.filter((entry) =>
        entry.id !== "per_sample" || currentFastCommAnalysis?.per_sample_available !== false);
      fastCommOptions.forEach((entry) => {
        const option = document.createElement("option");
        option.value = entry.id;
        option.textContent = entry.label;
        if (entry.id === previousModalityValue || (!previousModalityValue && entry.id === "focused_incoming")) {
          option.selected = true;
        }
        modalitySelect.appendChild(option);
      });
      if (!fastCommOptions.some((entry) => entry.id === modalitySelect.value)) {
        modalitySelect.value = "focused_incoming";
      }
      if (modalityLabel) {
        modalityLabel.textContent = "Plot type";
      }
      modalityField.classList.remove("hidden");
    } else {
      const currentModality = normalizeModalityId(previousModalityValue || ((currentModalitiesState || {}).default || "rna"));
      modalities.forEach((entry) => {
        const option = document.createElement("option");
        option.value = entry.id;
        option.textContent = entry.label;
        if (normalizeModalityId(entry.id) === currentModality) {
          option.selected = true;
        }
        modalitySelect.appendChild(option);
      });
      if (!modalitySelect.value && modalities.length) {
        modalitySelect.value = modalities[0].id;
      }
      if (modalityLabel) {
        modalityLabel.textContent = "Modality";
      }
      modalityField.classList.toggle("hidden", modalities.length <= 1 || ["cluster", "relative", "marker_network", "grn_network", "integrated_network", "integrated_cross_pathway"].includes(mode));
    }

    const currentPopulation = markerPopulationSelect.value;
    markerPopulationSelect.innerHTML = "";
    const fastcommPlotType = panelCommunicationPlotType(panelKey);
    const integratedPopulations = [...new Set([
      ...(currentMarkerAnalysis?.populations || []),
      ...(currentMarkerAnalysis?.networks || []).map(entry => entry.population),
      ...(currentDisplayFiltersMeta?.values?.[currentDisplayFiltersMeta?.default_secondary_field] || []),
    ].filter(Boolean))];
    const dropdownPopulations = modeSelect.value === "goelite_biomarkers" ? currentBiomarkerStates : modeSelect.value.startsWith("integrated_") ? integratedPopulations : modeSelect.value === "fastcomm_network" ? fastcommPopulations : networkPopulations;
    dropdownPopulations.forEach((population) => {
      const option = document.createElement("option");
      option.value = population;
      option.textContent = population;
      if (population === currentPopulation) {
        option.selected = true;
      }
      markerPopulationSelect.appendChild(option);
    });
    if (!markerPopulationSelect.value && dropdownPopulations.length) {
      markerPopulationSelect.value = dropdownPopulations[0];
    }

    const showMarkerPopulation =
      ((mode === "marker_network" || mode.startsWith("integrated_")) && dropdownPopulations.length > 0)
      || (mode === "fastcomm_network" && fastcommPopulations.length > 0 && fastCommPlotNeedsPopulation(fastcommPlotType))
      || (mode === "goelite_biomarkers" && dropdownPopulations.length > 0);
    const showGene = mode === "expression_umap" || mode === "violin";
    updatePanelFeatureInput(panelKey);
    const populationLabel = markerPopulationField.querySelector("span");
    if (populationLabel) {
      populationLabel.textContent = mode === "fastcomm_network" ? "Marker cell state" : "Marker cell state";
    }
    markerPopulationField.classList.toggle("hidden", !showMarkerPopulation);
    geneField.classList.toggle("hidden", !showGene);
    const showGrn = mode === "grn_network";
    if (showGrn) {
      const grnGenes = document.getElementById(panelElementId(panelKey, "grn-genes"));
      const feature = document.getElementById(panelElementId(panelKey, "gene-query"))?.value || "";
      if (grnGenes && !grnGenes.value.trim() && panelModality(panelKey) === "grn_tf") grnGenes.value = feature;
    }
    ["grn-genes-field", "grn-sample-field", "grn-cellstate-field", "grn-threshold-field", "grn-limit-field", "grn-description"].forEach((suffix) => {
      const el = document.getElementById(panelElementId(panelKey, suffix));
      if (el) {
        el.classList.toggle("hidden", !showGrn);
      }
    });
    // GRN edges use their own Sample / Cell type dropdowns — the generic display filters
    // don't apply to the network, so hide them to avoid confusion.
    const filterStack = document.getElementById(panelElementId(panelKey, "filter-stack"));
    if (filterStack) {
      filterStack.classList.toggle("hidden", showGrn || mode === "marker_network" || mode === "goelite_biomarkers" || mode.startsWith("integrated_"));
    }
    const densityRow = document.getElementById(panelElementId(panelKey, "marker-density-row"));
    if (densityRow) {
      densityRow.hidden = !(mode === "marker_heatmap" || (mode === "combplot" && panelCombUnit(panelKey) === "cells"));
    }
  });
}

function populateGrnDropdowns(panelKey, data) {
  const fill = (suffix, values, selected, allowAny = true) => {
    const sel = document.getElementById(panelElementId(panelKey, suffix));
    if (!sel) return;
    const desired = [...(allowAny ? [""] : []), ...(values || [])];
    const existing = Array.from(sel.options).map((o) => o.value);
    if (existing.length === desired.length && existing.every((v, i) => v === desired[i])) {
      if (desired.includes(selected)) sel.value = selected;
      return;
    }
    const current = selected ?? sel.value;
    sel.innerHTML = "";
    desired.forEach((v) => {
      const o = document.createElement("option");
      o.value = v;
      o.textContent = v === "" ? "All" : v;
      sel.appendChild(o);
    });
    if (desired.includes(current)) {
      sel.value = current;
    }
  };
  fill("grn-sample", data && data.available_samples, data?.sample);
  const sampleLabel = document.querySelector(`#${panelKey}-grn-sample-field > span`);
  if (sampleLabel) sampleLabel.textContent = data?.sample_field || "Sample";
  fill("grn-cellstate", data && data.available_cell_states, data?.cell_state, false);
  const input = document.getElementById(panelElementId(panelKey, "grn-genes"));
  if (input && !input.value.trim()) input.value = (data?.genes || []).join(", ");
  const suggestions = document.getElementById(`${panelKey}-grn-suggestions`);
  if (suggestions) {
    suggestions.replaceChildren(...(data?.available_factors || []).map(tf => {
      const option = document.createElement("option"); option.value = tf; return option;
    }));
  }
}

function setPanelGeneValue(panelKey, value) {
  const input = document.getElementById(panelElementId(panelKey, "gene-query"));
  if (input) {
    input.value = String(value || "");
  }
}

function buildMarkerHeatmapViewerUrl(jobId, modality) {
  const params = new URLSearchParams();
  params.set("modality", normalizeModalityId(modality));
  return `${withRootPath(`/jobs/${jobId}/marker/heatmap/viewer`)}?${params.toString()}`;
}

async function logClientEvent(jobId, message) {
  if (!jobId || !message) {
    return;
  }
  try {
    await fetch(apiPath(`/jobs/${jobId}/client-log`), {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ message }),
    });
  } catch (err) {
    console.debug("Client log failed", err);
  }
}

// Keep one live heatmap per panel in its original DOM location. Detaching an
// iframe reloads its document; hiding its sibling host preserves Morpheus state.
// Hidden views expire after five minutes, and large matrices are released on
// leaving the view. Job/state-layer changes release every retained iframe.
function removeMarkerHeatmapView(panelKey) {
  const view = markerHeatmapViews.get(panelKey);
  if (!view) return;
  clearTimeout(view.timer);
  view.controller?.abort();
  view.host.remove();
  markerHeatmapViews.delete(panelKey);
}
function disposeMarkerHeatmapViews() {
  for (const panelKey of [...markerHeatmapViews.keys()]) removeMarkerHeatmapView(panelKey);
}
function hideMarkerHeatmapView(panelKey) {
  const view = markerHeatmapViews.get(panelKey);
  if (!view) return;
  view.host.classList.add("hidden");
  clearTimeout(view.timer);
  if (view.failed || view.bytes > 64 * 1024 * 1024) removeMarkerHeatmapView(panelKey);
  else view.timer = setTimeout(() => removeMarkerHeatmapView(panelKey), 300000);
}
function showMarkerHeatmapView(panelKey, view) {
  clearTimeout(view.timer);
  document.getElementById(panelPlotId(panelKey)).classList.add("hidden");
  view.host.classList.remove("hidden");
  setPanelSummary(panelKey, view.summary);
}
window.addEventListener("message", event => {
  if (event.origin !== window.location.origin || !["marker-heatmap-dataset", "marker-heatmap-error", "marker-heatmap-empty"].includes(event.data?.type)) return;
  for (const [panelKey, view] of markerHeatmapViews) {
    if (event.source !== view.iframe.contentWindow) continue;
    if (event.data.type === "marker-heatmap-empty") {
      view.bytes = 0;
      view.summary = String(event.data.message || "No cells match the selected filters.");
      if (!view.host.classList.contains("hidden")) setPanelSummary(panelKey, view.summary);
      continue;
    }
    if (event.data.type === "marker-heatmap-error") {
      view.failed = true;
      view.summary = String(event.data.message || "Unable to load marker heatmap.");
      if (view.host.classList.contains("hidden")) removeMarkerHeatmapView(panelKey);
      else setPanelSummary(panelKey, view.summary);
      continue;
    }
    const count = Number(event.data.columns), rows = Number(event.data.rows);
    if (Number.isFinite(count) && count >= 0 && Number.isFinite(rows) && rows >= 0) {
      view.bytes = rows * count * 32; // conservative matrix/text/renderer estimate
      view.summary = `${count} individual cells; ${view.limit ? `up to ${view.limit} per sample per cell type` : "all cells"}. ${event.data.sampleField ? `Sample annotation: ${event.data.sampleField}.` : "Dataset treated as one sample."} Colours show per-gene standardized expression.`;
      if (!view.host.classList.contains("hidden")) setPanelSummary(panelKey, view.summary);
      else if (view.bytes > 64 * 1024 * 1024) removeMarkerHeatmapView(panelKey);
    }
  }
});
async function renderMarkerHeatmapViewer(jobId, panelKey) {
  const params = getDisplayFilterParams(panelKey);
  params.set("modality", panelModality(panelKey));
  params.set("cells_per_sample", String(panelCellsPerSample(panelKey)));
  const viewerPath = `${withRootPath(`/jobs/${jobId}/marker/heatmap/viewer`)}?${params.toString()}`;
  const key = `${explorePayloadCache.generation}|${viewerPath}`;
  const existing = markerHeatmapViews.get(panelKey);
  if (existing?.key === key && !existing.failed) {showMarkerHeatmapView(panelKey, existing); return;}
  removeMarkerHeatmapView(panelKey);
  resetVisualizationSurface(panelKey);
  const plot = document.getElementById(panelPlotId(panelKey));
  const host = document.createElement("div");
  host.className = "morpheus-host";
  const iframe = document.createElement("iframe");
  iframe.className = "morpheus-frame";
  iframe.title = "Interactive marker heatmap";
  iframe.loading = "eager";
  iframe.referrerPolicy = "no-referrer";
  host.appendChild(iframe);
  plot.after(host);
  const view = {key, host, iframe, controller: new AbortController(), bytes: Infinity, limit: panelCellsPerSample(panelKey),
    summary: "Preparing interactive marker heatmap…", timer: null};
  const viewerFailed = () => {
    if (markerHeatmapViews.get(panelKey) !== view) return;
    view.failed = true;
    view.summary = "Marker heatmap viewer could not load. Select another view and return to retry.";
    if (host.classList.contains("hidden")) removeMarkerHeatmapView(panelKey);
    else setPanelSummary(panelKey, view.summary);
  };
  iframe.addEventListener("error", viewerFailed);
  markerHeatmapViews.set(panelKey, view);
  showMarkerHeatmapView(panelKey, view);
  try {
    // Fetch the HTML once, so HTTP errors are observable even when the browser
    // never commits the failed iframe navigation. No duplicate HTML preflight.
    const response = await fetch(viewerPath, {signal: view.controller.signal});
    if (!response.ok) throw new Error(`Marker heatmap viewer returned HTTP ${response.status}.`);
    const html = await response.text();
    if (markerHeatmapViews.get(panelKey) !== view) return;
    const base = document.createElement("base");
    base.href = new URL(viewerPath, window.location.href).href;
    iframe.srcdoc = html.replace(/<head>/i, `<head>${base.outerHTML}`);
  } catch (error) {
    viewerFailed();
  }
  // The viewer handles script/dataset errors visibly. Its single dataset GET
  // supplies counts; no dataset HEAD or duplicate HTML request is needed.
}

// A missing or zero fold is neutral; it is not evidence of upregulation.
function networkFoldColor(value) {
  if (value === null || value === undefined || value === "" || !Number.isFinite(Number(value)) || Number(value) === 0) return "#cbd5e1";
  return Number(value) > 0 ? "#fca5a5" : "#7dd3fc";
}

function measurementLabel(modality) {
  const id = normalizeModalityId(modality);
  if (id === "grn_tf") return "Imputed TF activity";
  if (id === "grn") return "Predicted edge score";
  return id === "rna" ? "Expression" : "Abundance";
}

function grnNetworkDescription(payload) {
  const genes = (payload.genes || []).join(", ");
  const scope = `${payload.cell_state || "no cell type"}; ${payload.sample_field || "samples"}: ${payload.sample || "all"}`;
  return `Predicted TF → target connections involving ${genes || "the selected genes"} (${scope}). `
    + `Showing ${payload.n_edges || 0} of ${payload.n_matching_edges || 0} matching edges, ranked by |mean score|. `
    + `Scores average ${payload.n_aggregates || 0} sample × cell-type aggregates. `
    + "This view explores predicted connections; use Regulatory network to restrict targets to positive markers.";
}

function renderExpressionNetwork(panelKey, payload) {
  resetVisualizationSurface(panelKey);
  const plot = document.getElementById(panelPlotId(panelKey));
  if (plot) {
    // resetVisualizationSurface clears the container height; cytoscape needs a sized container,
    // otherwise it mounts blank (e.g. after a Plotly "no edges" message at a high threshold).
    plot.style.height = "560px";
    plot.style.minHeight = "560px";
  }
  const elements = (payload.elements || []).map((element) => {
    if (!element.data || !element.data.id || element.data.source) {
      return element;
    }
    return {
      data: {
        ...element.data,
        color: payload.node_encoding === "role"
          ? (element.data.role === "tf" ? "#facc15" : "#ef4444")
          : networkFoldColor(element.data.log2fc),
      },
    };
  });
  const maxEdgeScore = Math.max(...elements.filter(e => e.data?.source).map(e => Math.abs(Number(e.data.score) || 0)), 1e-12);
  if (!elements.length) {
    renderVisualizationMessage(panelKey, `No marker network was available for ${payload.population}.`, `${payload.population} marker network`);
    return;
  }
  expressionCyByPanel[panelKey] = cytoscape({
    container: plot,
    elements,
    style: [
      {
        selector: "node",
        style: {
          "background-color": "data(color)",
          label: "data(label)",
          color: "#0f172a",
          "font-size": (node) => payload.node_encoding === "role" ? (node.data("role") === "tf" ? 20 : 14) : 12,
          "font-weight": (node) => payload.node_encoding === "role" && node.data("role") === "tf" ? "bold" : "normal",
          "text-valign": "center",
          "text-halign": "center",
          width: (node) => payload.node_encoding === "role" && node.data("role") === "tf" ? 52 : 26,
          height: (node) => payload.node_encoding === "role" && node.data("role") === "tf" ? 52 : 26,
          "border-width": (node) => payload.node_encoding === "role" && node.data("queried") ? 3 : 0,
          "border-color": "#0f172a",
          shape: (node) => payload.node_encoding === "role" && node.data("role") === "tf" ? "diamond" : "ellipse",
        },
      },
      {
        selector: "edge",
        style: {
          // GRN widths are relative to this graph; raw scores remain available on hover.
          width: (edge) => {
            const s = Math.abs(Number(edge.data("score")) || 0);
            if (payload.node_encoding === "role") return 1 + 4 * s / maxEdgeScore;
            return s > 0 ? Math.max(1, Math.min(9, 1 + s * 24)) : 1.8;
          },
          "line-color": payload.node_encoding === "role" ? "#94a3b8" : networkEdgeColor,
          "target-arrow-color": payload.node_encoding === "role" ? "#94a3b8" : networkEdgeColor,
          "target-arrow-shape": networkEdgeArrowShape,
          "curve-style": "bezier",
          opacity: 0.85,
        },
      },
      {
        selector: "node:selected",
        style: {
          "border-width": 3,
          "border-color": "#0f172a",
        },
      },
    ],
    layout: payload.node_encoding === "role" ? {
      name: "concentric", animate: false, fit: true, padding: 45,
      concentric: (node) => node.data("queried") ? 2 : 1,
      levelWidth: () => 1, minNodeSpacing: 10, avoidOverlap: true,
      nodeDimensionsIncludeLabels: true,
    } : {
      name: "cose",
      animate: false,
      fit: true,
      padding: 36,
      randomize: true,
      idealEdgeLength: 80,
      nodeOverlap: 8,
      componentSpacing: 90,
    },
  });
  expressionCyByPanel[panelKey].on("tap", "node", (event) => {
    const gene = event?.target?.data("id");
    if (gene) {
      setPanelGeneValue(panelKey, gene);
    }
  });
  if (payload.node_encoding === "role") {
    expressionCyByPanel[panelKey].on("mouseover", "node, edge", (event) => {
      const item = event.target;
      const text = item.isNode() ? `${item.id()} — ${item.data("role") === "tf" ? "transcription factor" : "target"}`
        : `${item.data("source")} → ${item.data("target")}; predicted edge score ${item.data("score")}`;
      setNetworkHoverTooltip(panelKey, text, event.renderedPosition);
    });
    expressionCyByPanel[panelKey].on("mouseout", "node, edge", () => setNetworkHoverTooltip(panelKey, ""));
  }
}

function setNetworkHoverTooltip(panelKey, text, renderedPosition = null) {
  const plot = document.getElementById(panelPlotId(panelKey));
  if (!plot) {
    return;
  }
  let tooltip = plot.querySelector(".network-hover-tooltip");
  if (!tooltip) {
    tooltip = document.createElement("div");
    tooltip.className = "network-hover-tooltip";
    plot.appendChild(tooltip);
  }
  const message = String(text || "").trim();
  if (!message) {
    tooltip.classList.add("hidden");
    tooltip.textContent = "";
    return;
  }
  tooltip.textContent = message;
  tooltip.classList.remove("hidden");
  if (renderedPosition) {
    tooltip.style.left = `${Math.min(plot.clientWidth - 260, Math.max(12, renderedPosition.x + 12))}px`;
    tooltip.style.top = `${Math.min(plot.clientHeight - 120, Math.max(12, renderedPosition.y + 12))}px`;
  }
}

function fastCommNetworkSvg(cy, payload = {}) {
  const markup = cy.svg({ scale: 1, full: true });
  const legend = payload.communication_legend;
  if (!legend) return markup;
  const ns = "http://www.w3.org/2000/svg";
  const parsed = new DOMParser().parseFromString(markup, "image/svg+xml");
  const graph = parsed.documentElement;
  const size = getSvgIntrinsicSize(graph);
  const width = Math.max(850, size.width), legendHeight = 195;
  const svg = document.createElementNS(ns, "svg");
  svg.setAttribute("xmlns", ns);
  svg.setAttribute("width", String(width));
  svg.setAttribute("height", String(size.height + legendHeight));
  svg.setAttribute("viewBox", `0 0 ${width} ${size.height + legendHeight}`);
  graph.setAttribute("x", String((width - size.width) / 2));
  graph.setAttribute("y", "0");
  svg.appendChild(document.importNode(graph, true));
  const add = (name, attrs, text = null) => {
    const node = document.createElementNS(ns, name);
    Object.entries(attrs).forEach(([key, value]) => node.setAttribute(key, String(value)));
    if (text !== null) node.textContent = text;
    svg.appendChild(node);
    return node;
  };
  const y = size.height + 24;
  add("rect", { x: 0, y: size.height, width, height: legendHeight, fill: "#ffffff" });
  add("text", { x: 24, y, "font-family": "Arial", "font-size": 15, fill: "#111111" }, legend.node_title);
  const stops = legend.node_stops || [];
  // Explicit solid swatches form the gradient in both SVG and svg2pdf; this
  // avoids relying on PDF support for SVG paint-server gradients.
  for (let index = 0; index <= 20; index += 1) {
    const value = index / 20;
    const left = value <= .5 ? stops[0] : stops[1], right = value <= .5 ? stops[1] : stops[2];
    const blend = value <= .5 ? value * 2 : (value - .5) * 2;
    const color = "#" + [1, 3, 5].map((offset) => Math.round(
      parseInt(left.color.slice(offset, offset + 2), 16) * (1 - blend)
      + parseInt(right.color.slice(offset, offset + 2), 16) * blend
    ).toString(16).padStart(2, "0")).join("");
    add("rect", { x: 24 + index * 15, y: y + 12, width: 15, height: 13, fill: color });
  }
  ["Receiver (0)", "Balanced (0.5)", "Sender (1)"].forEach((text, index) =>
    add("text", { x: 24 + index * 157.5, y: y + 43, "text-anchor": index === 2 ? "end" : index === 1 ? "middle" : "start",
      "font-family": "Arial", "font-size": 13, fill: "#111111" }, text));
  add("circle", { cx: 405, cy: y + 19, r: 8, fill: legend.isolated_color, stroke: "#777777" });
  add("text", { x: 422, y: y + 24, "font-family": "Arial", "font-size": 13, fill: "#111111" }, "No displayed arrows");
  (legend.edges || []).forEach((edge, index) => {
    const ey = y + 72 + index * 24;
    add("line", { x1: 24, y1: ey, x2: 72, y2: ey, stroke: edge.color, "stroke-width": 4 });
    add("polygon", { points: `72,${ey - 5} 82,${ey} 72,${ey + 5}`, fill: edge.color });
    add("text", { x: 96, y: ey + 5, "font-family": "Arial", "font-size": 14, fill: "#111111" }, edge.label);
  });
  return new XMLSerializer().serializeToString(svg);
}

function renderFastCommNetwork(panelKey, payload) {
  resetVisualizationSurface(panelKey);
  const plot = document.getElementById(panelPlotId(panelKey));
  document.getElementById(`${panelPlotId(panelKey)}-communication-legend`)?.remove();
  const elements = payload.elements || [];
  if (!elements.length) {
    renderVisualizationMessage(panelKey, payload.message || `No fastComm interactions were available for ${payload.population}.`, "fastComm");
    return;
  }
  // Shared-layout and differential networks carry fixed node positions so several plots line up.
  const presetLayout = elements.filter((element) => !element.data?.source).every((element) => element.position);
  expressionCyByPanel[panelKey] = cytoscape({
    container: plot,
    elements,
    style: [
      {
        selector: "node",
        style: {
          "background-color": "data(color)",
          "z-index-compare": "manual",
          "z-index": 20,
          label: "data(label)",
          color: "#0f172a",
          "font-size": 12,
          "text-valign": "center",
          "text-halign": "center",
          width: 34,
          height: 34,
          "border-width": 1,
          "border-color": "#94a3b8",
        },
      },
      {
        selector: "node[node_type = 'focus']",
        style: {
          width: 52,
          height: 52,
          color: "#ffffff",
          "font-weight": 700,
          "border-width": 3,
          "border-color": "#134e4a",
        },
      },
      {
        selector: "edge",
        style: {
          width: "data(weight)",
          "z-index-compare": "manual",
          "z-index": 10,
          "line-color": "#0f766e",
          "target-arrow-color": "#0f766e",
          "target-arrow-shape": "triangle",
          "curve-style": "bezier",
          opacity: "data(edge_opacity)",
        },
      },
      {
        selector: "edge[edge_color]",
        style: {
          "line-color": "data(edge_color)",
          "target-arrow-color": "data(edge_color)",
        },
      },
      {
        selector: "edge[?context_only]",
        style: {
          "z-index-compare": "manual",
          "z-index": 0,
        },
      },
      {
        selector: "edge.hovered",
        style: {
          opacity: 1,
          "line-color": "#f97316",
          "target-arrow-color": "#f97316",
          label: "data(label)",
          color: "#0f172a",
          "font-size": 10,
          "text-background-color": "#ffffff",
          "text-background-opacity": 0.85,
          "text-background-padding": 3,
        },
      },
      {
        selector: "node:selected",
        style: {
          "border-width": 4,
          "border-color": "#f97316",
        },
      },
    ],
    layout: presetLayout
      ? { name: "preset", fit: true, padding: 56 }
      : {
        name: "circle",
        animate: true,
        fit: true,
        padding: 56,
      },
  });
  expressionCyByPanel[panelKey].on("mouseover", "edge", (event) => {
    event.target.addClass("hovered");
    setNetworkHoverTooltip(panelKey, event.target.data("tooltip"), event.renderedPosition);
  });
  expressionCyByPanel[panelKey].on("mouseout", "edge", (event) => {
    event.target.removeClass("hovered");
    setNetworkHoverTooltip(panelKey, "");
  });
  expressionCyByPanel[panelKey].on("mouseover", "node", (event) => {
    const node = event.target;
    if (node.data("sender_fraction") !== undefined) {
      setNetworkHoverTooltip(panelKey, `${node.data("label")}: ${node.data("outgoing_arrows")} outgoing, ${node.data("incoming_arrows")} incoming displayed arrows.`, event.renderedPosition);
    }
  });
  expressionCyByPanel[panelKey].on("mouseout", "node", () => setNetworkHoverTooltip(panelKey, ""));
  expressionCyByPanel[panelKey].on("tap", "edge", (event) => {
    event.target.addClass("hovered");
    setNetworkHoverTooltip(panelKey, event.target.data("tooltip"), event.renderedPosition);
  });
  expressionCyByPanel[panelKey].on("tap", "node", (event) => {
    const label = event?.target?.data("label");
    if (label) {
      const directionLabel = payload.direction === "global" ? "Global" : (payload.direction === "outgoing" ? "Outgoing" : "Incoming");
      setPanelSummary(panelKey, `${directionLabel} cell communication view${payload.population ? ` for ${payload.population}` : ""}; selected ${label}.`);
    }
  });
  if (payload.communication_legend) {
    const legend = document.createElement("div");
    legend.id = `${panelPlotId(panelKey)}-communication-legend`;
    legend.style.cssText = "padding:12px;background:white;color:#111;font-size:12px;line-height:1.5";
    const title = document.createElement("div");
    title.textContent = payload.communication_legend.node_title;
    const gradient = document.createElement("div");
    gradient.style.cssText = "width:260px;height:14px;background:linear-gradient(to right,#5e3c99,#f7f7f7,#018571)";
    const labels = document.createElement("div");
    labels.textContent = "Receiver (0) — balanced (0.5) — sender (1); gray: no displayed arrows.";
    legend.append(title, gradient, labels);
    (payload.communication_legend.edges || []).forEach((item) => {
      const row = document.createElement("div"), swatch = document.createElement("span");
      swatch.style.cssText = `display:inline-block;width:28px;border-top:3px solid ${item.color};margin-right:8px;vertical-align:middle`;
      row.append(swatch, document.createTextNode(item.label)); legend.appendChild(row);
    });
    plot.after(legend);
  }
}

function renderFastCommHeatmap(panelKey, payload) {
  resetVisualizationSurface(panelKey);
  const senders = payload.senders || [];
  const receivers = payload.receivers || [];
  if (!senders.length || !receivers.length) {
    renderVisualizationMessage(panelKey, payload.message || "No cell-state communication matrix is available.", "Cell communication heatmap");
    return;
  }
  Plotly.newPlot(panelPlotId(panelKey), [{
    type: "heatmap",
    x: receivers,
    y: senders,
    z: payload.z || [],
    text: payload.text || [],
    hovertemplate: "%{text}<extra></extra>",
    colorscale: [
      [0, "#eff6ff"],
      [0.4, "#38bdf8"],
      [0.75, "#0f766e"],
      [1, "#7c2d12"],
    ],
    colorbar: { title: "Summed score" },
  }], {
    title: "Cell-state communication strength",
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(255,255,255,0.94)",
    height: Math.max(520, senders.length * 18 + 130),
    margin: { t: 48, l: 150, r: 28, b: 150 },
    xaxis: { title: "Receiver state", automargin: true },
    yaxis: { title: "Sender state", automargin: true },
  }, { responsive: true });
}

function renderFastCommDotPlot(panelKey, payload) {
  resetVisualizationSurface(panelKey);
  const points = payload.points || [];
  if (!points.length) {
    renderVisualizationMessage(panelKey, payload.message || "No ligand-receptor points are available.", "Ligand-receptor dot plot");
    return;
  }
  const maxScore = Math.max(...points.map((point) => Number(point.score) || 0), 1e-9);
  Plotly.newPlot(panelPlotId(panelKey), [{
    type: "scatter",
    mode: "markers",
    x: points.map((point) => point.x),
    y: points.map((point) => point.y),
    text: points.map((point) => (
      `${point.sender_state} -> ${point.receiver_state}<br>` +
      `${point.y}<br>` +
      `score=${Number(point.score || 0).toFixed(3)}<br>` +
      `LR=${Number(point.lr_expression_score || 0).toFixed(3)}; response=${Number(point.receiver_response_score || 0).toFixed(3)}`
    )),
    marker: {
      size: points.map((point) => 8 + 26 * Math.sqrt((Number(point.score) || 0) / maxScore)),
      color: points.map((point) => Number(point.receiver_response_score) || 0),
      colorscale: [
        [0, "#dbeafe"],
        [0.45, "#14b8a6"],
        [1, "#f97316"],
      ],
      showscale: true,
      colorbar: { title: "Response score" },
      line: { color: "#0f172a", width: 0.5 },
      opacity: 0.82,
    },
    hovertemplate: "%{text}<extra></extra>",
  }], {
    title: `${payload.direction === "outgoing" ? "Outgoing" : "Incoming"} ligand-receptor evidence for ${payload.population}`,
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(255,255,255,0.94)",
    height: Math.max(520, Math.min(980, points.length * 18 + 140)),
    margin: { t: 48, l: 170, r: 40, b: 130 },
    xaxis: { title: payload.direction === "outgoing" ? "Receiver state" : "Sender state", automargin: true },
    yaxis: { title: "Ligand -> receptor", automargin: true },
  }, { responsive: true });
}

function renderFastCommTable(panelKey, payload) {
  resetVisualizationSurface(panelKey);
  const rows = payload.rows || [];
  const columns = payload.columns || [];
  if (!rows.length || !columns.length) {
    renderVisualizationMessage(panelKey, payload.message || "No significant interactions are available.", "Top interactions");
    return;
  }
  const labels = columns.map((column) => column
    .replace("fastcomm_score", "score")
    .replace("lr_expression_score_scaled", "LR expression")
    .replace("receiver_response_score", "response")
    .replaceAll("_", " "));
  const values = columns.map((column) => rows.map((row) => {
    const value = row[column];
    return Number.isFinite(Number(value)) && String(value).trim() !== "" ? Number(value).toFixed(3) : String(value ?? "");
  }));
  Plotly.newPlot(panelPlotId(panelKey), [{
    type: "table",
    header: {
      values: labels,
      align: "left",
      fill: { color: "#0f766e" },
      font: { color: "white", size: 11 },
    },
    cells: {
      values,
      align: "left",
      fill: { color: rows.map((_, index) => (index % 2 ? "#f8fafc" : "#ffffff")) },
      font: { color: "#0f172a", size: 10 },
      height: 24,
    },
  }], {
    title: payload.direction === "global" ? "Top significant cell-communication interactions" : `Top significant interactions for ${payload.population}`,
    paper_bgcolor: "rgba(0,0,0,0)",
    height: Math.max(520, Math.min(900, rows.length * 26 + 110)),
    margin: { t: 46, l: 12, r: 12, b: 12 },
  }, { responsive: true });
}

function renderFastCommPerSample(panelKey, payload) {
  resetVisualizationSurface(panelKey);
  const rows = payload.rows || [];
  if (!rows.length) {
    renderVisualizationMessage(panelKey, payload.message || "Per-sample communication scores are unavailable.", "Per-sample communication");
    return;
  }
  const states = [...new Set(rows.map((row) => row.state))];
  const traces = states.map((state) => {
    const stateRows = rows.filter((row) => row.state === state);
    return {
      type: "bar",
      name: state,
      x: stateRows.map((row) => row.sample),
      y: stateRows.map((row) => row.total_score),
      text: stateRows.map((row) => `${state}<br>${row.sample}<br>total=${Number(row.total_score || 0).toFixed(3)}<br>interactions=${row.n_interactions}`),
      hovertemplate: "%{text}<extra></extra>",
    };
  });
  Plotly.newPlot(panelPlotId(panelKey), traces, {
    title: `${payload.direction === "outgoing" ? "Outgoing" : "Incoming"} per-sample communication for ${payload.population}`,
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(255,255,255,0.94)",
    height: 560,
    margin: { t: 48, l: 64, r: 24, b: 120 },
    barmode: "group",
    xaxis: { title: payload.sample_key || "sample", automargin: true },
    yaxis: { title: "Summed communication score" },
    legend: { orientation: "h", y: -0.26 },
  }, { responsive: true });
}

function renderFastCommPlot(panelKey, payload) {
  const plotType = payload.plot_type || panelCommunicationPlotType(panelKey);
  if (plotType === "state_heatmap") {
    renderFastCommHeatmap(panelKey, payload);
    return;
  }
  if (plotType === "lr_dotplot") {
    renderFastCommDotPlot(panelKey, payload);
    return;
  }
  if (plotType === "top_table") {
    renderFastCommTable(panelKey, payload);
    return;
  }
  if (plotType === "per_sample") {
    renderFastCommPerSample(panelKey, payload);
    return;
  }
  renderFastCommNetwork(panelKey, payload);
}

function finiteExtent(values, fallbackMin = 0, fallbackMax = 1) {
  let min = Number.POSITIVE_INFINITY;
  let max = Number.NEGATIVE_INFINITY;
  (values || []).forEach((value) => {
    const numeric = Number(value);
    if (!Number.isFinite(numeric)) {
      return;
    }
    if (numeric < min) {
      min = numeric;
    }
    if (numeric > max) {
      max = numeric;
    }
  });
  if (!Number.isFinite(min) || !Number.isFinite(max)) {
    return [fallbackMin, fallbackMax];
  }
  return [min, max];
}

function relaxReferencePreviewLabels(labels, points, plotElement) {
  if (!Array.isArray(labels) || labels.length <= 1) {
    return labels || [];
  }

  const xValues = (points || []).map((point) => Number(point.x)).filter(Number.isFinite);
  const yValues = (points || []).map((point) => Number(point.y)).filter(Number.isFinite);
  labels.forEach((label) => {
    if (Number.isFinite(Number(label.x))) {
      xValues.push(Number(label.x));
    }
    if (Number.isFinite(Number(label.y))) {
      yValues.push(Number(label.y));
    }
  });

  const [xMin, xMax] = finiteExtent(xValues, 0, 1);
  const [yMin, yMax] = finiteExtent(yValues, 0, 1);
  const xRange = Math.max(xMax - xMin, 1);
  const yRange = Math.max(yMax - yMin, 1);
  const plotWidth = Math.max((plotElement?.clientWidth || 900) - 80, 480);
  const plotHeight = 520;
  const padX = (8 / plotWidth) * xRange;
  const padY = (5 / plotHeight) * yRange;
  const maxDx = xRange * 0.03;
  const maxDy = yRange * 0.03;

  const relaxed = labels.map((label) => {
    const text = String(label.population || "");
    const widthPx = Math.max(42, Math.min(170, text.length * 6.2));
    const heightPx = 18;
    return {
      ...label,
      x: Number(label.x),
      y: Number(label.y),
      anchorX: Number(label.x),
      anchorY: Number(label.y),
      halfWidth: (widthPx / plotWidth) * xRange * 0.5,
      halfHeight: (heightPx / plotHeight) * yRange * 0.5,
    };
  });

  for (let iteration = 0; iteration < 110; iteration += 1) {
    for (let index = 0; index < relaxed.length; index += 1) {
      const current = relaxed[index];
      for (let compareIndex = index + 1; compareIndex < relaxed.length; compareIndex += 1) {
        const other = relaxed[compareIndex];
        const dx = other.x - current.x;
        const dy = other.y - current.y;
        const overlapX = current.halfWidth + other.halfWidth + padX - Math.abs(dx);
        const overlapY = current.halfHeight + other.halfHeight + padY - Math.abs(dy);
        if (overlapX <= 0 || overlapY <= 0) {
          continue;
        }

        let pushX = overlapX * 0.35;
        let pushY = overlapY * 0.35;
        if (Math.abs(dx) < 1e-6) {
          pushX *= index % 2 === 0 ? -1 : 1;
        } else {
          pushX *= dx > 0 ? -1 : 1;
        }
        if (Math.abs(dy) < 1e-6) {
          pushY *= index % 2 === 0 ? -1 : 1;
        } else {
          pushY *= dy > 0 ? -1 : 1;
        }

        current.x += pushX;
        other.x -= pushX;
        current.y += pushY;
        other.y -= pushY;
      }
    }

    relaxed.forEach((label) => {
      label.x += (label.anchorX - label.x) * 0.14;
      label.y += (label.anchorY - label.y) * 0.14;
      label.x = Math.max(label.anchorX - maxDx, Math.min(label.anchorX + maxDx, label.x));
      label.y = Math.max(label.anchorY - maxDy, Math.min(label.anchorY + maxDy, label.y));
    });
  }

  return relaxed;
}

function buildPopulationCentroids(points) {
  const grouped = new Map();
  (points || []).forEach((point) => {
    const population = String(point.population || "").trim();
    const x = Number(point.x);
    const y = Number(point.y);
    if (!population || !Number.isFinite(x) || !Number.isFinite(y)) {
      return;
    }
    if (!grouped.has(population)) {
      grouped.set(population, { population, xs: [], ys: [] });
    }
    const entry = grouped.get(population);
    entry.xs.push(x);
    entry.ys.push(y);
  });
  return Array.from(grouped.values()).map((entry) => ({
    population: entry.population,
    x: median(entry.xs),
    y: median(entry.ys),
  }));
}

function buildSquareUmapAxes(points, paddingFraction = 0.08) {
  const finitePoints = (points || []).filter(
    (point) => Number.isFinite(Number(point?.x)) && Number.isFinite(Number(point?.y))
  );
  if (!finitePoints.length) {
    return {};
  }
  const xs = finitePoints.map((point) => Number(point.x));
  const ys = finitePoints.map((point) => Number(point.y));
  const [minX, maxX] = finiteExtent(xs, 0, 1);
  const [minY, maxY] = finiteExtent(ys, 0, 1);
  const xSpan = Math.max(maxX - minX, 1);
  const ySpan = Math.max(maxY - minY, 1);
  const xPad = xSpan * paddingFraction;
  const yPad = ySpan * Math.max(0.02, paddingFraction * 0.45);
  return {
    xaxis: {
      range: [minX - xPad, maxX + xPad],
      showgrid: false,
      zeroline: false,
      showticklabels: false,
      ticks: "",
    },
    yaxis: {
      range: [minY - yPad, maxY + yPad],
      showgrid: false,
      zeroline: false,
      showticklabels: false,
      ticks: "",
    },
  };
}

function buildParentUmapAxes(payload, fallbackPoints) {
  const bounds=payload?.coordinate_bounds;
  const points=bounds ? [{x:bounds.x[0],y:bounds.y[0]},{x:bounds.x[1],y:bounds.y[1]}] : fallbackPoints;
  const axes=buildSquareUmapAxes(points,0.06);
  for(const axis of [axes.xaxis,axes.yaxis])if(axis)axis.autorange=false;
  return axes;
}

function median(values) {
  if (!Array.isArray(values) || !values.length) {
    return 0;
  }
  const sorted = [...values].sort((a, b) => a - b);
  const middle = Math.floor(sorted.length / 2);
  if (sorted.length % 2 === 0) {
    return (sorted[middle - 1] + sorted[middle]) / 2;
  }
  return sorted[middle];
}

document.addEventListener("DOMContentLoaded", () => {
  initExplorerSandbox();
  initSpeciesSelect();
  initSampleRows();
  hookForms();
  syncAnalysisControls();
  updateWorkflowPanels(null);
  updateDifferentialUi(null);
  updateResetDataButton();
  loadReferencePreview();
  initWindowCount();
  initGeneSetBoxes();
  initChatTab();
  restoreJobFromUrl();
  window.addEventListener("pagehide", releaseBrowserPresence);
  window.addEventListener("pageshow", () => {
    const jobId = getResultsJobId();
    if (jobId) void syncBrowserPresence(jobId, true).catch(console.warn);
  });
});

async function restoreJobFromUrl() {
  const jobId = new URLSearchParams(window.location.search).get("job_id");
  if (!jobId) return;
  const summaryLayer = new URLSearchParams(window.location.search).get("summary_layer");
  if (summaryLayer && /^[a-zA-Z0-9_]+$/.test(summaryLayer)) document.cookie = `scalable_layer_${jobId}=${encodeURIComponent(summaryLayer)}; path=${APP_ROOT_PATH || "/"}; SameSite=Lax`;
  const session = jobSessionGeneration;
  const generation = explorePayloadCache.generation;
  const request = ++jobStatusRequest;
  const isCurrent = () => session === jobSessionGeneration && generation === explorePayloadCache.generation
    && request >= appliedJobStatusRequest && (!getResultsJobId() || getResultsJobId() === jobId);
  let accepted = false;
  try {
    const response = await fetch(apiPath(`/jobs/${encodeURIComponent(jobId)}/status`), {cache:"no-store"});
    const data = await parseApiResponse(response);
    if (!isCurrent()) return;
    appliedJobStatusRequest = request;
    if (!response.ok) throw new Error(data.detail || "Unable to reopen this job.");
    accepted = true;
    document.getElementById("species-select").value = data.species;
    document.getElementById("species-select").dispatchEvent(new Event("change"));
    document.getElementById("reference-select").value = data.reference;
    document.getElementById("reference-select").dispatchEvent(new Event("change"));
    for (const [name, value] of Object.entries(data.qc || {})) {
      const field = name === "analysis_mode" ? document.getElementById("analysis-mode")
        : document.querySelector(`#qc-form [name="${name}"]`);
      if (field && !Array.isArray(value)) field.value = value == null ? "" : String(value);
    }
    const analysis = document.getElementById("analysis-mode");
    if (analysis) analysis.value = data.analysis_mode || data.qc?.analysis_mode || "supervised";
    syncAnalysisControls();
    const imputed = data.qc?.impute_modalities || [];
    if (imputed.length) document.getElementById("qc-impute-modality-select").value = imputed.includes("all") ? "all" : imputed[0];
    applyJobStatus(jobId, data);
    if (analysis?.value === "existing") await loadExistingAnnotations(jobId, data.qc?.existing_state_column, data.qc);
    if (["queued", "processing"].includes(data.status) ||
        ["queued", "processing"].includes(data.differential_ui?.status)) {
      startStatusPolling(jobId);
    }
    if (data.status === "completed") {
      if (await ensureExploreResultsReady(jobId, data)) {
        if (activeExplorerTab === "run") setExplorerTab("explore");
        await restoreSummaryResultLink();
      }
    }
  } catch (error) {
    if (!accepted && !isCurrent()) return;
    alert(error.message || "Unable to reopen this job.");
  } finally {
    if (session === jobSessionGeneration) {
      restoringSavedSession = false;
      if (!currentJobStatus) loadReferencePreview();
    }
  }
}

function updateReferenceStudyLink() {
  const link = document.getElementById("reference-study-link");
  const text = document.getElementById("reference-study-citation");
  if (!link || !text) return;
  link.classList.add("hidden");
  link.removeAttribute("href");
  text.textContent = "";
  const reference = selectedReferenceConfig();
  const citation = typeof reference?.study_citation === "string" ? reference.study_citation.trim() : "";
  const address = typeof reference?.study_url === "string" ? reference.study_url.trim() : "";
  if (!citation || !address) return;
  let url;
  try { url = new URL(address); } catch (_) { return; }
  if (!['http:', 'https:'].includes(url.protocol)) return;
  link.href = url.href;
  text.textContent = citation;
  link.classList.remove("hidden");
}

function initSpeciesSelect() {
  const speciesSelect = document.getElementById("species-select");
  const referenceSelect = document.getElementById("reference-select");

  registry.species.forEach((sp) => {
    const option = document.createElement("option");
    option.value = sp.id;
    option.textContent = sp.label;
    speciesSelect.appendChild(option);
  });

  speciesSelect.addEventListener("change", () => {
    const selected = registry.species.find((sp) => sp.id === speciesSelect.value);
    referenceSelect.innerHTML = "";
    if (!selected) {
      updateReferenceStudyLink();
      updateImputeModalityField();
      return;
    }
    selected.references.forEach((ref) => {
      const option = document.createElement("option");
      option.value = ref.id;
      option.textContent = ref.label;
      referenceSelect.appendChild(option);
    });
    updateReferenceChangeState();
    referenceSelect.dispatchEvent(new Event("change"));
  });

  referenceSelect.addEventListener("change", () => {
    updateReferenceStudyLink();
    updateImputeModalityField();
    updateReferenceChangeState();
    loadReferencePreview();
  });

  if (registry.species.length) {
    speciesSelect.value = registry.species[0].id;
    speciesSelect.dispatchEvent(new Event("change"));
  }
}

function updateImputeModalityField() {
  const field = document.getElementById("qc-impute-modality-field");
  const select = document.getElementById("qc-impute-modality-select");
  if (!field || !select) {
    return;
  }
  const reference = selectedReferenceConfig();
  const supported = Array.from(new Set(((reference && reference.impute_modalities) || []).map((value) => normalizeModalityId(value, "")))).filter(Boolean);
  field.classList.toggle("hidden", supported.length === 0);
  if (!supported.length) {
    select.value = "none";
    return;
  }
  Array.from(select.options).forEach((option) => {
    if (option.value === "none" || option.value === "all") {
      option.hidden = false;
      option.disabled = false;
      return;
    }
    const enabled = supported.includes(normalizeModalityId(option.value, ""));
    option.hidden = !enabled;
    option.disabled = !enabled;
  });
  const current = select.value;
  if (current !== "none" && current !== "all" && !supported.includes(normalizeModalityId(current, ""))) {
    select.value = "none";
  }
}

function selectedReferenceDiffersFromLoadedJob() {
  const species = document.getElementById("species-select").value;
  const reference = document.getElementById("reference-select").value;
  if (document.getElementById("analysis-mode")?.value === "existing" && !reference) return false;
  if (!currentJobSpecies || !currentJobReference) {
    return false;
  }
  return species !== currentJobSpecies || reference !== currentJobReference;
}

function updateReferenceChangeState() {
  referenceRerunPending = Boolean(
    document.getElementById("qc-job-id").value.trim()
      && currentJobStatus === "completed"
      && selectedReferenceDiffersFromLoadedJob()
  );

  if (referenceRerunPending) {
    updateWorkflowPanels("uploaded");
    document.getElementById("differential-panel").classList.add("hidden");
    document.getElementById("baseline-results-view").classList.add("hidden");
    document.getElementById("differential-results-view").classList.add("hidden");
    clearGeneSuggestions();
    clearDisplayFilters();
    resetDifferentialResults();
    currentMarkerAnalysisByModality = { rna: null };
    currentFastCommAnalysis = null;
    document.getElementById("qc-cell-status").textContent =
      "Reference changed. Click Save QC and run to realign the uploaded data against the newly selected reference.";
    return;
  }

  updateWorkflowPanels(currentJobStatus);
  if (currentJobStatus === "completed" && currentDifferentialState) {
    updateDifferentialUi(currentDifferentialState);
  }
}

function initSampleRows() {
  document.getElementById("add-sample-btn").addEventListener("click", () => {
    if (sampleCount >= MAX_SAMPLES) {
      alert(`You can only upload ${MAX_SAMPLES} files per job.`);
      return;
    }
    addSampleRow();
  });
  addSampleRow();
}

function addSampleRow() {
  const container = document.getElementById("sample-container");
  const row = document.createElement("div");
  row.className = "sample-row";
  row.innerHTML = `
    <label class="field sample-inline-field">
      <span class="sample-inline-label">Sample name</span>
      <input type="text" class="sample-name" placeholder="e.g. Sample_${sampleCount + 1}" required>
    </label>
    <label class="field sample-inline-field">
      <span class="sample-inline-label">H5/H5AD file</span>
      <input type="file" class="sample-file" accept="${document.getElementById("analysis-mode")?.value === "existing" ? ".h5ad" : ".h5,.h5ad"}" required>
    </label>
    <div class="sample-actions">
      <button type="button" class="ghost-btn remove-sample">Remove</button>
    </div>
  `;
  container.appendChild(row);
  row.querySelector(".remove-sample").addEventListener("click", () => {
    row.remove();
    sampleCount = Math.max(0, sampleCount - 1);
  });
  sampleCount += 1;
}

function hookForms() {
  document.getElementById("job-form").addEventListener("submit", handleJobSubmit);
  document.getElementById("job-form").addEventListener("change", (event) => {
    if (event.target.matches(".sample-file, .sample-name")) {
      uploadSelectionDirty = true;
      updateAnalysisRunControl();
    }
  });
  document.getElementById("qc-form").addEventListener("submit", handleQcSubmit);
  document.getElementById("analysis-mode")?.addEventListener("change", () => {
    syncAnalysisControls();
    if (document.getElementById("analysis-mode").value === "existing") {
      const jobId = document.getElementById("qc-job-id").value;
      if (jobId) loadExistingAnnotations(jobId);
    }
    loadReferencePreview();
  });
  document.getElementById("differential-form").addEventListener("submit", handleDifferentialSubmit);
  document.getElementById("results-form").addEventListener("submit", handleResultsSubmit);
  document.getElementById("reset-data-btn").addEventListener("click", async () => {
    try { await stopCurrentAnalysis(); resetWorkspaceData(); }
    catch (err) { alert(err.message); }
  });
  document.getElementById("stop-analysis-btn")?.addEventListener("click", async () => {
    try { await stopCurrentAnalysis(); await loadJobState(getResultsJobId()); }
    catch (err) { alert(err.message); }
  });
  document.getElementById("results-job-id").addEventListener("change", handleResultsJobChange);
  VISUALIZATION_PANELS.forEach((panelKey) => {
    document.getElementById(panelElementId(panelKey, "mode")).addEventListener("change", () => {
      updateExpressionModeOptions();
      loadVisualizationPanel(panelKey);
    });
    document.getElementById(panelElementId(panelKey, "modality")).addEventListener("change", () => {
      const datalist = document.getElementById(`${panelKey}-feature-suggestions`);
      if (datalist) {
        datalist.innerHTML = "";
        delete datalist.dataset.catalogKey;
      }
      updatePanelFeatureInput(panelKey, { value: "" });
      loadedGeneSuggestionsSignature = "";
      updateExpressionModeOptions();
      void (async () => {
        await loadGeneSuggestions(getResultsJobId());
        loadVisualizationPanel(panelKey);
      })();
    });
    document.getElementById(panelElementId(panelKey, "gene-query")).addEventListener("change", () => {
      loadVisualizationPanel(panelKey);
    });
    document.getElementById(panelElementId(panelKey, "marker-population")).addEventListener("change", () => {
      loadVisualizationPanel(panelKey);
    });
    const densitySelect = document.getElementById(panelElementId(panelKey, "marker-density"));
    if (densitySelect) {
      densitySelect.addEventListener("change", () => loadVisualizationPanel(panelKey));
    }
    document.getElementById(panelElementId(panelKey, "association-x"))?.addEventListener("change", () => loadVisualizationPanel(panelKey));
    ["grn-genes", "grn-sample", "grn-cellstate", "grn-limit"].forEach((suffix) => {
      const el = document.getElementById(panelElementId(panelKey, suffix));
      if (el) {
        el.addEventListener("change", () => loadVisualizationPanel(panelKey));
      }
    });
    const grnThreshold = document.getElementById(panelElementId(panelKey, "grn-threshold"));
    if (grnThreshold) {
      grnThreshold.addEventListener("input", () => {
        const lbl = document.getElementById(panelElementId(panelKey, "grn-threshold-value"));
        if (lbl) {
          lbl.textContent = Number(grnThreshold.value).toFixed(3);
        }
      });
      grnThreshold.addEventListener("change", () => loadVisualizationPanel(panelKey));
    }
    document.getElementById(panelElementId(panelKey, "filter1-field")).addEventListener("change", () => {
      syncDisplayFilterValueOptions(panelKey, 1);
      loadVisualizationPanel(panelKey);
    });
    document.getElementById(panelElementId(panelKey, "filter2-field")).addEventListener("change", () => {
      syncDisplayFilterValueOptions(panelKey, 2);
      loadVisualizationPanel(panelKey);
    });
    document.getElementById(panelElementId(panelKey, "filter1-values")).addEventListener("change", () => {
      loadVisualizationPanel(panelKey);
    });
    document.getElementById(panelElementId(panelKey, "filter2-values")).addEventListener("change", () => {
      loadVisualizationPanel(panelKey);
    });
    document.getElementById(`download-${panelKey}-image-btn`).addEventListener("click", (event) => {
      event.preventDefault();
      downloadVisualizationImage(panelKey);
    });
  });
  document.getElementById("plot-dot-scale").addEventListener("change", () => {
    VISUALIZATION_PANELS.forEach((panelKey) => {
      renderVisualizationPanel(panelKey);
    });
  });
  document.getElementById("download-differential-left-btn").addEventListener("click", (event) => {
    event.preventDefault();
    downloadDifferentialLeftPdf();
  });
  document.getElementById("download-differential-gene-btn").addEventListener("click", (event) => {
    event.preventDefault();
    downloadDifferentialGenePdf();
  });
  document.getElementById("differential-viz-mode").addEventListener("change", () => {
    syncDifferentialPopulationSelect(currentDifferentialState);
    updateDifferentialDownloadButton();
    loadDifferentialVisualization();
  });
  document.getElementById("differential-population").addEventListener("change", () => {
    if (!currentDifferentialState) {
      return;
    }
    const nextState = {
      ...currentDifferentialState,
      config: {
        ...(currentDifferentialState.config || {}),
        population_col: document.getElementById("differential-population").value,
      },
    };
    currentDifferentialState = markDifferentialConfigDirty(nextState);
    updateDifferentialUi(currentDifferentialState);
  });
  document.getElementById("differential-modality").addEventListener("change", async () => {
    if (!currentDifferentialState) return;
    clearDifferentialGeneFilter();
    const modality = normalizeModalityId(document.getElementById("differential-modality").value || "rna");
    const config = {...currentDifferentialState.config, modality};
    const matching = (currentDifferentialState.completed_comparisons || []).filter(entry => {
      if (entry.modality !== modality) return false;
      let identity;
      try { identity = JSON.parse(entry.contrast); } catch (_) { return false; }
      return ["population_col", "sample_field", "comparison_type"].every(k => (identity[k] || "") === (config[k] || "")) &&
        ["group1_samples", "group2_samples"].every(k => JSON.stringify([...(identity[k] || [])].sort()) === JSON.stringify([...(config[k] || [])].sort()));
    });
    if (matching.length) {
      await selectCompletedDifferential(matching[matching.length - 1].id);
    } else {
      ++savedComparisonSelectionRequest;
      currentDifferentialState = markDifferentialConfigDirty({...currentDifferentialState, config});
      updateDifferentialUi(currentDifferentialState);
    }
  });
  document.getElementById("differential-sample-field").addEventListener("change", () => {
    if (!currentDifferentialState) {
      return;
    }
    document.getElementById("differential-comparison-type").dataset.userSelected = "";
    currentDifferentialState = markDifferentialConfigDirty({
      ...currentDifferentialState,
      config: {
        ...(currentDifferentialState.config || {}),
        sample_field: document.getElementById("differential-sample-field").value,
        group1_samples: [],
        group2_samples: [],
        comparison_type: null,
      },
    });
    updateDifferentialUi(currentDifferentialState);
  });
  document.getElementById("differential-comparison-type").addEventListener("change", (event) => {
    event.target.dataset.userSelected = "yes";
    if (currentDifferentialState) currentDifferentialState = markDifferentialConfigDirty({
      ...currentDifferentialState, config: {...currentDifferentialState.config, comparison_type: event.target.value},
    });
  });
  ["differential-group1", "differential-group2"].forEach(id => {
    document.getElementById(id).addEventListener("change", () => {
      if (!currentDifferentialState) return;
      const group1 = getMultiSelectValues(document.getElementById("differential-group1"));
      const group2 = getMultiSelectValues(document.getElementById("differential-group2"));
      const select = document.getElementById("differential-comparison-type");
      const defaultType = new Set([...group1, ...group2]).size > 5 ? "pseudobulk" : "cells";
      const comparisonType = select.dataset.userSelected ? select.value
        : ((currentDifferentialState.comparison_types || []).includes(defaultType) ? defaultType : "cells");
      currentDifferentialState = markDifferentialConfigDirty({...currentDifferentialState,
        config: {...currentDifferentialState.config, group1_samples: group1, group2_samples: group2, comparison_type: comparisonType}});
      updateDifferentialUi(currentDifferentialState);
    });
  });
  document.getElementById("differential-result-population").addEventListener("change", () => {
    currentDifferentialGene = "";
    currentDifferentialInteraction = null;
    loadDifferentialVisualization();
  });
  // The gene filter. `change` fires when a datalist suggestion is picked or the field is
  // committed; `search` fires when the native clear button of a type=search empties it.
  const geneFilterInput = differentialGeneFilterInput();
  if (geneFilterInput) {
    const applyGeneFilter = () => {
      const next = String(geneFilterInput.value || "").trim();
      if (next === currentDifferentialGeneFilter) {
        return;
      }
      currentDifferentialGeneFilter = next;
      loadDifferentialVisualization();
    };
    geneFilterInput.addEventListener("change", applyGeneFilter);
    geneFilterInput.addEventListener("search", applyGeneFilter);
    geneFilterInput.addEventListener("keydown", (event) => {
      if (event.key === "Enter") {
        event.preventDefault();
        applyGeneFilter();
      }
    });
  }
  initToggleMultiSelect(document.getElementById("differential-group1"));
  initToggleMultiSelect(document.getElementById("differential-group2"));
  attachDifferentialLrToggleHandlers();
}

let savedComparisonSelectionRequest = 0;
let savedComparisonWritePromise = Promise.resolve();
async function selectCompletedDifferential(contrast) {
  const request = ++savedComparisonSelectionRequest;
  const jobId = getResultsJobId();
  const generation = explorePayloadCache.generation;
  const isCurrent = () => request === savedComparisonSelectionRequest
    && generation === explorePayloadCache.generation && jobId === getResultsJobId();
  ++differentialVisualizationRequest;
  ++differentialDetailRequest;
  const write = savedComparisonWritePromise.catch(() => {}).then(async () => {
    if (!isCurrent()) return null;
    const response = await fetch(apiPath(`/jobs/${jobId}/differential/select?contrast=${encodeURIComponent(contrast)}`), {method: "POST"});
    const body = await response.json();
    if (!response.ok) throw new Error(body.detail || "Comparison selection failed");
    return body;
  });
  savedComparisonWritePromise = write;
  try {
    const body = await write;
    if (!isCurrent() || !body) return false;
    updateDifferentialUi(body);
    setResultMode("differential");
    return true;
  } catch (error) {
    if (isCurrent()) document.getElementById("differential-message").textContent = error.message;
    return false;
  }
}

function markDifferentialConfigDirty(state) {
  if (!state || state.status !== "completed") {
    return state;
  }
  return {
    ...state,
    status: "idle",
    progress: 0,
    run_id: null,
    archive_url: null,
    heatmap_svg_url: null,
    heatmap_pdf_url: null,
    heatmap_png_url: null,
    result_populations: [],
    visualization_populations: {},
    networks: [],
    default_result_population: null,
    message: "Differential settings changed. Run cellHarmony-differential to analyze the updated configuration.",
  };
}

function updateResetDataButton() {
  const button = document.getElementById("reset-data-btn");
  if (!button) {
    return;
  }
  const hasDataset = Boolean(document.getElementById("upload-job-id").value.trim() || currentJobStatus);
  button.classList.toggle("hidden", !hasDataset);
}

function resetWorkspaceData(options = {}) {
  releaseBrowserPresence();
  ++jobSessionGeneration;
  uploadSelectionDirty = false;
  qcSubmissionJobId = "";
  restoringSavedSession = false;
  explorePayloadCache.clear();
  VISUALIZATION_PANELS.forEach(panel => {panelVisualizationRequest[panel] += 1;});
  setSessionUrl(null);
  if (pollTimer) {
    clearInterval(pollTimer);
    pollTimer = null;
  }

  panelPlotData = {
    viz1: null,
    viz2: null,
  };
  loadedResultsJobId = null;
  loadedGeneSuggestionsSignature = "";
  loadedDisplayFiltersJobId = null;
  resetExploreResultsReadiness();
  currentDisplayFiltersMeta = null;
  previousJobStatus = "";
  currentJobStatus = "";
  currentJobSpecies = "";
  currentJobReference = "";
  referenceRerunPending = false;
  currentMarkerAnalysis = null;
  currentMarkerAnalysisByModality = { rna: null };
  currentFastCommAnalysis = null;
  currentModalitiesState = { default: "rna", available: [{ id: "rna", label: "RNA", feature_label: "gene", example_feature: "MPO" }] };
  currentDifferentialState = null;
  currentDifferentialGene = "";
  currentDifferentialPopulation = "";
  lastDownloadArtifactSignature = "";

  if (differentialCy) {
    differentialCy.destroy();
    differentialCy = null;
  }
  VISUALIZATION_PANELS.forEach((panelKey) => {
    const cy = expressionCyByPanel[panelKey];
    if (cy) {
      cy.destroy();
      expressionCyByPanel[panelKey] = null;
    }
  });

  document.getElementById("upload-job-id").value = "";
  document.getElementById("qc-job-id").value = "";
  document.getElementById("results-job-id").value = "";
  const uploadJobIdDisplay = document.getElementById("upload-job-id-display");
  uploadJobIdDisplay.textContent = "";
  uploadJobIdDisplay.classList.add("hidden");

  document.getElementById("download-links").innerHTML = "";
  document.getElementById("job-log").textContent = "";
  document.getElementById("qc-cell-status").textContent = "QC cell counts will appear here while the analysis runs.";
  document.getElementById("differential-message").textContent =
    "Differential analysis is enabled when the job contains two or more samples.";
  document.getElementById("differential-archive-link").classList.add("hidden");

  setUploadProgress(0, false);
  document.getElementById("job-progress").style.width = "0%";
  document.getElementById("job-progress-label").textContent = "0%";
  document.getElementById("differential-progress").style.width = "0%";
  document.getElementById("differential-progress-label").textContent = "0%";

  clearGeneSuggestions();
  clearDisplayFilters();
  updateExpressionModeOptions();
  resetDifferentialResults();

  VISUALIZATION_PANELS.forEach((panelKey) => {
    resetVisualizationSurface(panelKey);
    setPanelSummary(panelKey, "");
    setPanelGeneValue(panelKey, "");
  });

  const previewPlot = document.getElementById("reference-preview-plot");
  try {
    Plotly.purge(previewPlot);
  } catch (_) {
    // Ignore Plotly cleanup errors when the plot is not initialized.
  }
  previewPlot.innerHTML = "";

  const qcLivePlot = document.getElementById("qc-live-plot");
  try {
    Plotly.purge(qcLivePlot);
  } catch (_) {
    // Ignore Plotly cleanup errors when the plot is not initialized.
  }
  qcLivePlot.innerHTML = "";
  const qcLiveLegend = document.getElementById("qc-live-legend");
  if (qcLiveLegend) qcLiveLegend.hidden = true;
  const qcLiveCaption = document.getElementById("qc-live-caption");
  if (qcLiveCaption) {
    qcLiveCaption.textContent = "Live counts parsed from alignment log.";
  }
  const ambientLivePlot = document.getElementById("ambient-live-plot");
  if (ambientLivePlot) {
    try {
      Plotly.purge(ambientLivePlot);
    } catch (_) {
      // Ignore Plotly cleanup errors when the plot is not initialized.
    }
    ambientLivePlot.innerHTML = "";
  }
  const ambientLiveCaption = document.getElementById("ambient-live-caption");
  if (ambientLiveCaption) {
    ambientLiveCaption.textContent = "Ambient RNA correction percentages will appear here when correction is performed.";
  }

  if (!options.preserveUploads) {
    const sampleContainer = document.getElementById("sample-container");
    sampleContainer.innerHTML = "";
    sampleCount = 0;
    addSampleRow();
  }
  updateImputeModalityField();

  setExplorerTab("run");
  updateWorkflowPanels(null);
  updateDifferentialUi(null);
  updateResetDataButton();
  loadReferencePreview();
}

function readableApiError(detail, status) {
  if (Array.isArray(detail)) {
    return [...new Set(detail.map(issue => {
      const field = (issue.loc || []).filter(value => typeof value === "string" && !["body", "query", "path"].includes(value)).pop() || "setting";
      if (field === "analysis_mode") {
        return issue.input === "existing"
          ? "The server has not loaded Use Existing yet. Restart scALABLE, then reload this page."
          : "Choose Supervised, Unsupervised, Both or Use Existing.";
      }
      const label = {max_k:"Max K",min_genes:"Min genes",min_counts:"Min counts",min_cells:"Min cells",mit_percent:"Mito %"}[field] || field.replaceAll("_", " ");
      if (field === "max_k") return "Max K must be a whole number of 2 or more, or left blank.";
      if (issue.type === "missing") return `${label} is required.`;
      if (["int_parsing", "int_type", "int_from_float"].includes(issue.type)) return `${label} must be a whole number.`;
      return `Check ${label} and try again.`;
    }))].join(" ") || "Check the selected settings and try again.";
  }
  const text = typeof detail === "string" ? detail.trim() : "";
  // Older servers return Pydantic's exception string, including local paths
  // and source snippets. Translate it even before that server is restarted.
  if (/analysis_mode/.test(text) && /string_pattern_mismatch|match pattern/.test(text)) {
    return /existing/.test(text)
      ? "The server has not loaded Use Existing yet. Restart scALABLE, then reload this page."
      : "Choose Supervised, Unsupervised, Both or Use Existing.";
  }
  if ([502, 503, 504].includes(status)) return "The server could not respond in time. Please try again shortly.";
  if (!text || /Traceback|File ["']|<(!doctype|html)|validation errors?:/i.test(text)) {
    return status === 422 ? "Check the selected settings and try again."
      : "The request could not be completed. Please try again; technical details are recorded in the server log.";
  }
  return text;
}

function decodeApiResponse(rawText, status) {
  if (!rawText) return status >= 400 ? {detail: readableApiError("", status)} : {};
  let data;
  try { data = JSON.parse(rawText); }
  catch (_) { return {detail: readableApiError(rawText, status)}; }
  if (status >= 400) {
    if (!data || typeof data !== "object" || Array.isArray(data)) return {detail: readableApiError(data, status)};
    return {...data, detail: readableApiError(data.detail, status)};
  }
  return data;
}

async function parseApiResponse(resp) {
  return decodeApiResponse(await resp.text(), resp.status);
}

function existingUploadError(mode, filenames) {
  if (mode !== "existing") return "";
  const invalid = filenames.find(name => !name.toLowerCase().endsWith(".h5ad"));
  return invalid ? `${invalid} cannot be used with Use Existing. Upload an .h5ad file with saved clusters or cell types. For a 10x .h5 counts file, choose Supervised, Unsupervised or Both.` : "";
}

function setUploadProgress(percent, visible = true) {
  const shell = document.getElementById("upload-progress-shell");
  const fill = document.getElementById("upload-progress");
  const label = document.getElementById("upload-progress-label");
  const normalized = Math.max(0, Math.min(100, Math.round(Number(percent) || 0)));
  shell.classList.toggle("hidden", !visible);
  fill.style.width = `${normalized}%`;
  label.textContent = `${normalized}%`;
}

function uploadFormDataWithProgress(url, formData, onProgress) {
  return new Promise((resolve, reject) => {
    const xhr = new XMLHttpRequest();
    xhr.open("POST", url);
    xhr.responseType = "text";

    xhr.upload.onprogress = (event) => {
      if (!event.lengthComputable || !onProgress) {
        return;
      }
      onProgress((event.loaded / event.total) * 100);
    };

    xhr.onload = () => {
      const data = decodeApiResponse(xhr.responseText || "", xhr.status);
      resolve({ ok: xhr.status >= 200 && xhr.status < 300, status: xhr.status, data });
    };

    xhr.onerror = () => reject(new Error("Upload failed."));
    xhr.onabort = () => reject(new Error("Upload cancelled."));
    xhr.send(formData);
  });
}

function initializeBrowserPresenceClientId() {
  const fresh = window.crypto?.randomUUID?.() || `browser-${Date.now()}-${Math.random().toString(36).slice(2)}`;
  try {
    // Preserve only on reload. A newly opened/duplicated tab gets its own lease
    // even when the browser copies sessionStorage from an opener.
    const reload = performance.getEntriesByType("navigation")[0]?.type === "reload";
    const id = (reload && sessionStorage.getItem("scalable_browser_client_id")) || fresh;
    sessionStorage.setItem("scalable_browser_client_id", id);
    return id;
  } catch (_) { return fresh; }
}

function nextBrowserPresenceSequence() {
  browserPresenceSequence = Math.max(browserPresenceSequence + 1, Date.now());
  return browserPresenceSequence;
}

async function syncBrowserPresence(jobId, refresh = false) {
  if (!jobId || window.__SCALABLE_VIEWER__) return;
  const changed = browserPresenceJobId !== jobId;
  if (changed) {
    releaseBrowserPresence();
    browserPresenceJobId = jobId;
    browserPresenceTimer = setInterval(() => {
      void syncBrowserPresence(jobId, true).catch(console.warn);
    }, 20000);
  }
  if (!changed && !refresh) return;
  const response = await fetch(apiPath(`/jobs/${jobId}/browser-presence`), {
    method: "POST", headers: {"Content-Type": "application/json"}, keepalive: true,
    body: JSON.stringify({client_id: browserPresenceClientId, state: "active", sequence: nextBrowserPresenceSequence()}),
  });
  if (!response.ok) throw new Error("Unable to register this browser session. Retry before starting analysis.");
}

function releaseBrowserPresence() {
  if (browserPresenceTimer) clearInterval(browserPresenceTimer);
  browserPresenceTimer = null;
  const jobId = browserPresenceJobId;
  browserPresenceJobId = "";
  if (!jobId || window.__SCALABLE_VIEWER__) return;
  const body = JSON.stringify({client_id: browserPresenceClientId, state: "leaving", sequence: nextBrowserPresenceSequence()});
  const url = apiPath(`/jobs/${jobId}/browser-presence`);
  if (!navigator.sendBeacon?.(url, new Blob([body], {type: "application/json"}))) {
    void fetch(url, {method: "POST", headers: {"Content-Type": "application/json"}, body, keepalive: true}).catch(() => {});
  }
}

async function stopCurrentAnalysis() {
  const jobId = getResultsJobId();
  if (!jobId) return;
  if (stopSubmissionInFlight) throw new Error("The current analysis is already stopping.");
  ++jobSessionGeneration;
  stopSubmissionInFlight = true;
  updateAnalysisRunControl();
  try {
    const response = await fetch(apiPath(`/jobs/${jobId}/cancel`), {method: "POST"});
    const data = await parseApiResponse(response);
    if (!response.ok) throw new Error(data.detail || "Unable to stop this analysis.");
    if (response.status === 202) {
      document.getElementById("qc-cell-status").textContent = "Stopping analysis…";
      throw new Error("The analysis is stopping. Wait for the stopped status before starting a new session.");
    }
    return data;
  } finally {
    stopSubmissionInFlight = false;
    updateAnalysisRunControl();
  }
}

async function handleJobSubmit(evt) {
  evt.preventDefault();
  if (uploadSubmissionInFlight) return;
  if (qcSubmissionJobId) { alert("Wait for the analysis to finish starting before replacing this session."); return; }
  const species = document.getElementById("species-select").value;
  const reference = document.getElementById("reference-select").value;
  const formData = new FormData();
  formData.append("species", species);
  formData.append("reference", reference);
  formData.append("analysis_mode", document.getElementById("analysis-mode")?.value || "supervised");

  const rows = document.querySelectorAll("#sample-container .sample-row");
  if (!rows.length) {
    alert("Add at least one sample.");
    return;
  }

  for (const row of rows) {
    const nameInput = row.querySelector(".sample-name");
    const fileInput = row.querySelector(".sample-file");
    if (!nameInput.value || !fileInput.files.length) {
      alert("Each row needs both a sample name and a file.");
      return;
    }
    formData.append("sample_names", nameInput.value.trim());
    formData.append("files", fileInput.files[0]);
  }

  const inputError = existingUploadError(document.getElementById("analysis-mode")?.value,
    Array.from(rows, row => row.querySelector(".sample-file").files[0].name));
  if (inputError) { alert(inputError); return; }

  const formats = new Set(Array.from(rows, row =>
    row.querySelector('.sample-file').files[0].name.toLowerCase().split('.').pop()));
  if (formats.has('h5ad') && formats.size > 1) {
    alert('Upload H5AD files together, or 10x H5 files together; mixing the two formats is not supported.');
    return;
  }

  const submitBtn = document.getElementById("upload-submit-btn");
  const previousJobId = getResultsJobId();
  if (previousJobId) formData.append("previous_job_id", previousJobId);
  uploadSubmissionInFlight = true;
  let session;
  try {
    submitBtn.disabled = true;
    await stopCurrentAnalysis();
    resetWorkspaceData({preserveUploads: true});
    session = jobSessionGeneration;
    setUploadProgress(0, true);
    const resp = await uploadFormDataWithProgress(apiPath("/jobs"), formData, (percent) => {
      if (session === jobSessionGeneration) setUploadProgress(percent, true);
    });
    if (session !== jobSessionGeneration) return;
    if (!resp.ok) {
      throw new Error(resp.data.detail || "Failed to create job.");
    }
    const data = resp.data;
    uploadSelectionDirty = false;
    setSessionUrl(data.job_id);
    setUploadProgress(100, true);
    document.getElementById("upload-job-id").value = data.job_id;
    const uploadJobIdDisplay = document.getElementById("upload-job-id-display");
    uploadJobIdDisplay.textContent = data.job_id;
    uploadJobIdDisplay.classList.remove("hidden");
    document.getElementById("qc-job-id").value = data.job_id;
    document.getElementById("results-job-id").value = data.job_id;
    loadedResultsJobId = null;
    resetExploreResultsReadiness();
    setResultMode("baseline");
    updateResetDataButton();
    await loadJobState(data.job_id);
  } catch (err) {
    setUploadProgress(0, false);
    alert(err.message);
  } finally {
    uploadSubmissionInFlight = false;
    submitBtn.disabled = false;
    updateAnalysisRunControl();
  }
}

async function handleQcSubmit(evt) {
  evt.preventDefault();
  if (uploadSelectionDirty || uploadSubmissionInFlight) {
    alert("Upload the newly selected data before running QC.");
    return;
  }
  const jobId = document.getElementById("qc-job-id").value.trim();
  if (!jobId) {
    alert("Enter a job id.");
    return;
  }
  if (qcSubmissionJobId === jobId) return;
  if (["queued", "processing"].includes(currentJobStatus)) {
    startStatusPolling(jobId);
    return;
  }
  const payload = {
    analysis_mode: document.getElementById("analysis-mode")?.value || "supervised",
    existing_state_column: evt.target.existing_state_column?.value || null,
    existing_counts_source: evt.target.existing_counts_source?.value || "auto",
    existing_embedding_key: evt.target.existing_embedding_key?.value || null,
    umap_fit_mode: evt.target.umap_fit_mode?.value || "landmark",
    max_k: evt.target.max_k?.value.trim() ? Number(evt.target.max_k.value) : null,
    min_genes: evt.target.min_genes.value,
    min_counts: evt.target.min_counts.value,
    min_cells: evt.target.min_cells.value,
    mit_percent: evt.target.mit_percent.value,
    align_cutoff: evt.target.align_cutoff.value,
    ambient_correction: evt.target.ambient_correction.value,
    impute_modalities: (() => {
      const value = evt.target.impute_modality ? evt.target.impute_modality.value : "none";
      return value && value !== "none" ? [value] : [];   // "all" expands on the backend
    })(),
  };
  if (payload.analysis_mode === "existing" && evt.target.existing_state_column?.dataset.loading === "true") return;
  if (payload.analysis_mode === "existing" && !payload.existing_state_column) {
    alert("Select an existing cell-state / cluster column before running. Wait for annotation inspection if it is still loading.");
    return;
  }
  if (payload.analysis_mode === "existing" && !payload.existing_embedding_key) {
    alert("UMAP or t-SNE coordinates missing. Please select Supervised or Unsupervised to assign coordinates before proceeding.");
    return;
  }
  // App-specific QC controls, supplied only by interfaces that add them.
  if (typeof window.scalableQcOptions === "function") {
    Object.assign(payload, window.scalableQcOptions(evt.target));
  }
  ++jobSessionGeneration;
  const session = jobSessionGeneration;
  if (pollTimer) { clearInterval(pollTimer); pollTimer = null; }
  qcSubmissionJobId = jobId;
  updateAnalysisRunControl();
  document.getElementById("qc-cell-status").textContent = "Starting analysis…";
  const isCurrentJob = () => session === jobSessionGeneration && document.getElementById("qc-job-id").value.trim() === jobId;
  const recoverActiveSubmission = async (resp) => {
    if (resp.status !== 409 || !isCurrentJob()) return false;
    const statusResp = await fetch(apiPath(`/jobs/${jobId}/status`), { cache: "no-store" });
    const status = await statusResp.json();
    if (!statusResp.ok || !["queued", "processing"].includes(status.status)) return false;
    if (!isCurrentJob()) return true;
    applyJobStatus(jobId, status);
    startStatusPolling(jobId);
    return true;
  };
  try {
    await syncBrowserPresence(jobId, true);
    if (!isCurrentJob()) return;
    if (selectedReferenceDiffersFromLoadedJob()) {
      const configureResp = await fetch(apiPath(`/jobs/${jobId}/configure`), {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          species: document.getElementById("species-select").value,
          reference: document.getElementById("reference-select").value,
        }),
      });
      const configureData = await parseApiResponse(configureResp);
      if (!configureResp.ok) {
        if (await recoverActiveSubmission(configureResp)) return;
        throw new Error(configureData.detail || "Failed to update the job reference.");
      }
      if (!isCurrentJob()) return;
      currentJobSpecies = configureData.species || currentJobSpecies;
      currentJobReference = configureData.reference || currentJobReference;
      referenceRerunPending = false;
      currentDifferentialState = null;
      lastDownloadArtifactSignature = "";
      panelPlotData = {
        viz1: null,
        viz2: null,
      };
      currentMarkerAnalysis = null;
      currentFastCommAnalysis = null;
      loadedResultsJobId = null;
      resetExploreResultsReadiness();
      clearGeneSuggestions();
      clearDisplayFilters();
      document.getElementById("download-links").innerHTML = "";
      resetDifferentialResults();
      document.getElementById("differential-panel").classList.add("hidden");
      updateExpressionModeOptions();
      updateWorkflowPanels(configureData.status || "uploaded");
    }

    let resp = await fetch(apiPath(`/jobs/${jobId}/qc`), {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    let data = await resp.json();
    if (!resp.ok) {
      if (await recoverActiveSubmission(resp)) return;
      throw new Error(data.detail || "Failed to save QC.");
    }
    if (!isCurrentJob()) return;
    resp = await fetch(apiPath(`/jobs/${jobId}/run`), { method: "POST" });
    data = await resp.json();
    if (!resp.ok) {
      if (await recoverActiveSubmission(resp)) return;
      throw new Error(data.detail || "Failed to queue job.");
    }
    if (!isCurrentJob()) return;
    loadedResultsJobId = null;
    resetExploreResultsReadiness(jobId);
    setResultMode("baseline");
    currentJobStatus = "queued";
    updateWorkflowPanels("queued");
    document.getElementById("qc-cell-status").textContent = "Analysis queued. Waiting for a worker…";
    startStatusPolling(jobId);
  } catch (err) {
    if (isCurrentJob()) {
      document.getElementById("qc-cell-status").textContent = err.message;
      alert(err.message);
    }
  } finally {
    if (qcSubmissionJobId === jobId) qcSubmissionJobId = "";
    updateAnalysisRunControl();
  }
}

async function handleDifferentialSubmit(evt) {
  evt.preventDefault();
  const session = jobSessionGeneration;
  const jobId = document.getElementById("results-job-id").value.trim();
  if (!jobId) {
    alert("Enter a completed job id in Section 3 first.");
    return;
  }
  const payload = {
    modality: document.getElementById("differential-modality").value || "rna",
    population_col: document.getElementById("differential-population").value,
    sample_field: document.getElementById("differential-sample-field").value,
    group1_samples: getMultiSelectValues(document.getElementById("differential-group1")),
    group2_samples: getMultiSelectValues(document.getElementById("differential-group2")),
    comparison_type: document.getElementById("differential-comparison-type").value || "cells",
    max_cells_per_state_sample: 500,
  };

  try {
    await syncBrowserPresence(jobId, true);
    if (session !== jobSessionGeneration || jobId !== getResultsJobId()) return;
    const resp = await fetch(apiPath(`/jobs/${jobId}/differential`), {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    const data = await parseApiResponse(resp);
    if (session !== jobSessionGeneration || jobId !== getResultsJobId()) return;
    if (!resp.ok) {
      throw new Error(data.detail || "Failed to start differential analysis.");
    }
    updateDifferentialUi(data);
    setExplorerTab("differential");
    startStatusPolling(jobId);
  } catch (err) {
    alert(err.message);
  }
}

async function handleResultsJobChange() {
  const jobId = document.getElementById("results-job-id").value.trim();
  if (!jobId) {
    return;
  }
  loadedResultsJobId = null;
  resetExploreResultsReadiness();
  await loadJobState(jobId);
}

function handleResultsSubmit(evt) {
  evt.preventDefault();
  refreshResults();
}

async function loadJobState(jobId, quiet = false) {
  if (!jobId) return;
  const key = `${jobSessionGeneration}:${jobId}`;
  if (statusLoads.has(key)) return statusLoads.get(key);
  const request = loadJobStateOnce(jobId, quiet);
  statusLoads.set(key, request);
  try { return await request; }
  finally { if (statusLoads.get(key) === request) statusLoads.delete(key); }
}

async function loadJobStateOnce(jobId, quiet = false) {
  const session = jobSessionGeneration;
  const generation = explorePayloadCache.generation;
  const request = ++jobStatusRequest;
  const isCurrent = () => session === jobSessionGeneration && generation === explorePayloadCache.generation
    && request >= appliedJobStatusRequest && getResultsJobId() === jobId;
  let accepted = false;
  try {
    const resp = await fetch(apiPath(`/jobs/${jobId}/status?t=${Date.now()}`), { cache: "no-store" });
    const data = await resp.json();
    if (!isCurrent()) return;
    appliedJobStatusRequest = request;
    if (!resp.ok) {
      throw new Error(data.detail || "Status request failed.");
    }
    accepted = true;
    applyJobStatus(jobId, data);
    if ((data.analysis_mode || data.qc?.analysis_mode) === "existing" &&
        document.getElementById("existing-state-column")?.dataset.jobId !== jobId) {
      await loadExistingAnnotations(jobId, data.qc?.existing_state_column, data.qc);
    }
  } catch (err) {
    if (!accepted && !isCurrent()) return;
    if (quiet) console.warn(err);
    else alert(err.message);
  }
}

function startStatusPolling(jobId) {
  if (pollTimer) {
    clearInterval(pollTimer);
  }
  pollTimer = setInterval(() => pollStatus(jobId), 2000);
  pollStatus(jobId);
}

async function pollStatus(jobId) {
  await loadJobState(jobId, true);
}

function setSessionUrl(jobId) {
  if (window.__SCALABLE_VIEWER__) return;
  const url = new URL(window.location.href);
  if (jobId) url.searchParams.set("job_id", jobId);
  else url.searchParams.delete("job_id");
  if (url.href !== window.location.href) window.history.replaceState(null, "", url);
}

function applyJobStatus(jobId, data) {
  if (getResultsJobId() && getResultsJobId() !== jobId) return;
  void syncBrowserPresence(jobId).catch(console.warn);
  explorePayloadCache.setIdentity(JSON.stringify([jobId, data.execution_id, data.status, data.analysis_completed_at,
    data.cluster_key, data.active_cell_state_layer, data.reference, data.bundle?.built_utc,
    data.artifacts?.combined_h5ad, data.modality_artifacts]));
  setSessionUrl(jobId);
  previousJobStatus = currentJobStatus;
  currentJobStatus = String(data.status || "").trim().toLowerCase();
  ensureBiologySummaryButton();
  currentJobSpecies = String(data.species || currentJobSpecies || "");
  currentJobReference = String(data.reference || currentJobReference || "");
  currentAnalysisMode = data.analysis_mode || data.qc?.analysis_mode || "supervised";
  initializeBothPanelModes(jobId);
  currentAnalysisLayers = data.cell_state_layers || null;
  activeAnalysisLayer = data.active_cell_state_layer || data.cluster_key || "";
  clusterAssociationsAvailable = currentAnalysisMode === "both" && data.status === "completed";
  currentBiomarkersAvailable = Boolean(data.icgs3_analysis?.goelite?.available) && activeAnalysisLayer !== "supervised_state";
  currentBiomarkerStates = currentAnalysisLayers?.layers?.find(layer=>layer.key===activeAnalysisLayer)?.states || (data.icgs3_analysis?.clusters || []).map(cluster => activeAnalysisLayer === "unsupervised_state" ? (currentAnalysisLayers?.names?.[cluster] || cluster) : cluster);
  renderAnalysisLayers(jobId);
  currentMarkerAnalysis = data.marker_analysis && data.marker_analysis.enabled ? data.marker_analysis : null;
  currentMarkerAnalysisByModality = data.marker_analysis_by_modality || { rna: currentMarkerAnalysis };
  currentFastCommAnalysis = data.fastcomm_analysis || null;
  currentModalitiesState = data.modalities || { default: "rna", available: [{ id: "rna", label: "RNA", feature_label: "gene", example_feature: "MPO" }] };
  updateExpressionModeOptions();
  updateWorkflowPanels(referenceRerunPending ? "uploaded" : (data.status || null));
  document.getElementById("job-progress").style.width = `${data.progress || 0}%`;
  document.getElementById("job-progress-label").textContent = `${data.progress || 0}%`;
  document.getElementById("job-log").textContent = formatPanelLogTail(data.log_head || [], data.log_tail || []);
  renderQcLiveProgress(data);
  if (!referenceRerunPending) {
    document.getElementById("qc-cell-status").textContent = buildQcCellSummary(data);
  }

  if (!document.getElementById("upload-job-id").value) {
    document.getElementById("upload-job-id").value = jobId;
    const uploadJobIdDisplay = document.getElementById("upload-job-id-display");
    uploadJobIdDisplay.textContent = jobId;
    uploadJobIdDisplay.classList.remove("hidden");
  }
  if (!document.getElementById("qc-job-id").value) {
    document.getElementById("qc-job-id").value = jobId;
  }
  if (!document.getElementById("results-job-id").value) {
    document.getElementById("results-job-id").value = jobId;
  }
  updateResetDataButton();

  updateDifferentialUi(data.differential_ui || null);
  updateReferenceChangeState();

  const alignmentJustCompleted =
    previousJobStatus !== "completed" &&
    currentJobStatus === "completed" &&
    !referenceRerunPending;

  if (alignmentJustCompleted) {
    exploreAutoOpenPendingJobId = jobId;
  }

  if (data.status === "completed" && !referenceRerunPending) {
    const artifactSignature = JSON.stringify(Object.keys(data.artifacts || {}).sort());
    if (artifactSignature !== lastDownloadArtifactSignature) {
      lastDownloadArtifactSignature = artifactSignature;
    }
    if (data.default_gene) {
      VISUALIZATION_PANELS.forEach((panelKey) => {
        const mode = getPanelSelectValue(panelKey, "mode");
        if (!requiresGeneMode(mode)) {
          return;
        }
        const input = document.getElementById(panelElementId(panelKey, "gene-query"));
        if (input && !String(input.value || "").trim()) {
          const modality = panelModality(panelKey);
          input.value = normalizeModalityId(modality) === "rna"
            ? data.default_gene
            : preferredFeatureForModality(modality);
        }
      });
    }
    void ensureExploreResultsReady(jobId, data).catch((err) => {
      console.warn(err);
    });
  } else {
    resetExploreResultsReadiness(jobId);
    currentMarkerAnalysis = null;
    currentMarkerAnalysisByModality = { rna: null };
    currentFastCommAnalysis = null;
    currentModalitiesState = data.modalities || { default: "rna", available: [{ id: "rna", label: "RNA", feature_label: "gene", example_feature: "MPO" }] };
    updateExpressionModeOptions();
    clearDisplayFilters();
  }

  const pipelineActive = data.status === "queued" || data.status === "processing";
  const differentialStatus = (data.differential_ui || {}).status;
  const differentialActive = differentialStatus === "queued" || differentialStatus === "processing";
  if (!pipelineActive && !differentialActive && pollTimer) {
    clearInterval(pollTimer);
    pollTimer = null;
  }
}

function updateAnalysisRunControl() {
  const button = document.querySelector('#qc-form button[type="submit"]');
  if (!button) return;
  const submitting = Boolean(qcSubmissionJobId && qcSubmissionJobId === document.getElementById("qc-job-id")?.value.trim());
  const pipelineActive = ["queued", "processing"].includes(currentJobStatus);
  const active = pipelineActive || ["queued", "processing"].includes(currentDifferentialState?.status);
  const stop = document.getElementById("stop-analysis-btn");
  if (stop) {
    stop.classList.toggle("hidden", !active && !stopSubmissionInFlight);
    stop.disabled = stopSubmissionInFlight;
    stop.textContent = stopSubmissionInFlight ? "Stopping…" : "Stop analysis";
  }
  const inspectingExisting = document.getElementById("analysis-mode")?.value === "existing" &&
    document.getElementById("existing-state-column")?.dataset.loading === "true";
  button.disabled = submitting || active || uploadSelectionDirty || uploadSubmissionInFlight || stopSubmissionInFlight || inspectingExisting || (document.getElementById("analysis-mode")?.value === "existing" &&
    (!document.getElementById("existing-embedding-key")?.value || !document.getElementById("existing-state-column")?.value));
  button.textContent = uploadSelectionDirty ? "Upload new data first" : active ? (!pipelineActive ? "Differential running…" : currentJobStatus === "queued" ? "Queued…" : "Running…")
    : submitting ? "Starting…" : inspectingExisting ? "Inspecting annotations…" : "Save QC and run";
  button.setAttribute("aria-busy", String(submitting || active));
}

function updateWorkflowPanels(status) {
  updateAnalysisRunControl();
  const normalizedStatus = String(status || "").trim().toLowerCase();
  const hasUploadedJob = Boolean(normalizedStatus);
  const hasStartedQcRun = hasUploadedJob && normalizedStatus !== "uploaded";
  const hasCompletedAlignment = normalizedStatus === "completed";
  const hasExploreReady = hasCompletedAlignment && areExploreResultsReady();
  const runGrid = document.getElementById("sandbox-run-grid");
  const qcPanel = document.getElementById("qc-panel");
  const qcLivePanel = document.getElementById("qc-live-panel");
  const differentialPanel = document.getElementById("differential-panel");
  const exploreControlsPanel = document.getElementById("explore-controls-panel");
  const previewPanel = document.getElementById("reference-preview-panel");
  const baseline = document.getElementById("baseline-results-view");
  const differential = document.getElementById("differential-results-view");
  const exploreTabButton = document.querySelector('.workspace-tab-btn[data-tab="explore"]');
  const differentialTabButton = document.querySelector('.workspace-tab-btn[data-tab="differential"]');

  qcPanel.classList.toggle("hidden", !hasUploadedJob);
  qcLivePanel.classList.toggle("hidden", !hasStartedQcRun);
  differentialPanel.classList.toggle("hidden", !hasCompletedAlignment);
  exploreControlsPanel.classList.toggle("hidden", !hasExploreReady);
  previewPanel.classList.toggle("hidden", hasUploadedJob || ["unsupervised", "existing"].includes(document.getElementById("analysis-mode")?.value));
  if (runGrid) {
    runGrid.classList.toggle("preupload-mode", !hasUploadedJob);
    runGrid.classList.toggle("workflow-mode", hasUploadedJob);
  }
  if (exploreTabButton) {
    // Large saved sessions need time to load their expression matrices. Keep
    // the tab visible so loading does not look like missing saved results.
    exploreTabButton.classList.toggle("hidden", !hasCompletedAlignment);
    exploreTabButton.disabled = !hasExploreReady;
    exploreTabButton.textContent = hasCompletedAlignment && !hasExploreReady
      ? "Explore (loading…)" : "Explore";
    exploreTabButton.setAttribute("aria-busy", String(hasCompletedAlignment && !hasExploreReady));
  }
  if (differentialTabButton) {
    differentialTabButton.classList.toggle("hidden", !hasCompletedAlignment);
    differentialTabButton.disabled = !hasCompletedAlignment;
  }

  if (!hasCompletedAlignment) {
    baseline.classList.add("hidden");
    differential.classList.add("hidden");
  } else if (!hasExploreReady) {
    baseline.classList.add("hidden");
  }
  syncExplorerWorkspace(activeExplorerTab);
}

async function loadReferencePreview() {
  if (restoringSavedSession) return;
  const previewPanel = document.getElementById("reference-preview-panel");
  if (currentJobStatus || ["unsupervised", "existing"].includes(document.getElementById("analysis-mode")?.value)) {
    previewPanel.classList.add("hidden");
    return;
  }

  const species = document.getElementById("species-select").value;
  const reference = document.getElementById("reference-select").value;
  const plot = document.getElementById("reference-preview-plot");
  if (!species || !reference) {
    Plotly.purge(plot);
    plot.innerHTML = "";
    return;
  }

  try {
    const resp = await fetch(
      apiPath(`/meta/reference-preview?species=${encodeURIComponent(species)}&reference=${encodeURIComponent(reference)}`)
    );
    const payload = await parseApiResponse(resp);
    if (!resp.ok) {
      throw new Error(payload.detail || "Reference preview request failed.");
    }
    renderReferencePreview(payload);
  } catch (err) {
    Plotly.purge(plot);
    plot.innerHTML = `<div class="empty-state">${err.message || "Unable to load reference preview."}</div>`;
  }
}

function renderReferencePreview(payload) {
  const plot = document.getElementById("reference-preview-plot");
  const populations = [...new Set((payload.points || []).map((point) => point.population))];
  const colorMap = buildReferencePreviewColorMap(populations);
  const relaxedLabels = relaxReferencePreviewLabels(payload.labels || [], payload.points || [], plot);

  const pointTrace = {
    type: "scattergl",
    mode: "markers",
    x: (payload.points || []).map((point) => point.x),
    y: (payload.points || []).map((point) => point.y),
    text: (payload.points || []).map((point) => point.population),
    hovertemplate: "%{text}<extra></extra>",
    marker: {
      size: 2,
      opacity: 0.5,
      color: (payload.points || []).map((point) => colorMap.get(point.population)),
    },
    showlegend: false,
  };

  Plotly.newPlot(
    plot,
    [pointTrace],
    {
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.94)",
      margin: { t: 8, l: 8, r: 8, b: 8 },
      height: 640,
      annotations: relaxedLabels.map((label) => ({
        x: label.x,
        y: label.y,
        text: label.population,
        showarrow: false,
        xref: "x",
        yref: "y",
        xanchor: "center",
        yanchor: "middle",
        font: {
          size: 11,
          color: "#0f172a",
        },
        bgcolor: "rgba(255,255,255,0)",
        opacity: 1,
      })),
      xaxis: { visible: false, showgrid: false, zeroline: false },
      yaxis: { visible: false, showgrid: false, zeroline: false, scaleanchor: "x", scaleratio: 1 },
      hovermode: "closest",
    },
    { responsive: true, displayModeBar: false }
  );
}

function parseProgressPercent(value) {
  if (typeof value === "number") {
    return Number.isFinite(value) ? value : 0;
  }
  if (typeof value === "string") {
    const parsed = Number.parseFloat(value.replace("%", "").trim());
    return Number.isFinite(parsed) ? parsed : 0;
  }
  return 0;
}

function getStatusLogLines(data) {
  const head = Array.isArray(data && data.log_head) ? data.log_head : [];
  const tail = Array.isArray(data && data.log_tail) ? data.log_tail : [];
  const progress = Array.isArray(data && data.qc_progress_log) ? data.qc_progress_log : [];
  return head.concat(tail, progress).map((line) => String(line || ""));
}

function formatPanelLogTail(headLines, tailLines) {
  const head = Array.isArray(headLines) ? headLines : [];
  const tail = Array.isArray(tailLines) ? tailLines : [];
  if (!head.length && !tail.length) {
    return "";
  }
  const noisyPatterns = [
    /\[mem\]\[timing\]/i,
    /Loading input files:\s+\d+%/i,
    /Downsampling clusters:\s+\d+%/i,
    /Computing marker statistics:\s+\d+%/i,
  ];
  const cleanHead = head.filter((line) => {
    const value = String(line || "");
    return !noisyPatterns.some((pattern) => pattern.test(value));
  });
  const filteredTail = tail.filter((line) => {
    const value = String(line || "");
    return !noisyPatterns.some((pattern) => pattern.test(value));
  });
  const selectedTail = (filteredTail.length ? filteredTail : tail).slice(-120);
  if (!cleanHead.length) {
    return selectedTail.join("");
  }
  const seen = new Set(cleanHead.map((line) => String(line)));
  const dedupedTail = selectedTail.filter((line) => !seen.has(String(line)));
  return cleanHead.concat(dedupedTail).join("");
}

function extractQcThresholdState(lines) {
  const state = {
    total: null,
    minGenesThreshold: null,
    afterMinGenes: null,
    minCountsThreshold: null,
    afterMinCounts: null,
    afterMito: null,
    mapped: null,
    alignmentThreshold: null,
  };
  const values = Array.isArray(lines) ? lines : [];
  for (const rawLine of values) {
    const line = String(rawLine || "");
    const alignment = line.match(/Applied min_alignment_score=([+-]?[\d.eE+-]+)\.\s*Excluded\s+\d+\s+cells,\s*kept\s+(\d+)/i);
    if (alignment) {
      state.alignmentThreshold = Number(alignment[1]);
      state.mapped = Number(alignment[2]);
      continue;
    }
    let match = line.match(/(?:reimported\s+)?adata shape:\s*\((\d+),/i);
    if (match) {
      state.total = Number(match[1]);
      continue;
    }
    match = line.match(/Cells remaining after min_genes\s+([0-9.]+)\s+filtering:\s*(\d+)/i);
    if (match) {
      state.minGenesThreshold = Number(match[1]);
      state.afterMinGenes = Number(match[2]);
      continue;
    }
    match = line.match(/Cells remaining after min_counts\s+([0-9.]+)\s+filtering:\s*(\d+)/i);
    if (match) {
      state.minCountsThreshold = Number(match[1]);
      state.afterMinCounts = Number(match[2]);
      continue;
    }
    match = line.match(/Cells remaining after mito-percent filtering:\s*(\d+)/i);
    if (match) {
      state.afterMito = Number(match[1]);
    }
  }
  if (!Number.isFinite(state.total)) {
    const fallbackTotal = [state.afterMito, state.afterMinCounts, state.afterMinGenes].find((value) => Number.isFinite(value));
    if (Number.isFinite(fallbackTotal)) {
      state.total = fallbackTotal;
    }
  }
  return state;
}

function getQcThresholdInput(name) {
  const input = document.querySelector(`#qc-form [name="${name}"]`);
  const parsed = Number.parseFloat(String((input && input.value) || "").trim());
  return Number.isFinite(parsed) ? parsed : null;
}

function extractAmbientCorrectionState(lines) {
  const rows = [];
  const seen = new Map();
  for (const line of lines) {
    const match = String(line || "").match(/Auto-selected rho for library '(.+?)':\s*([0-9.]+)/i);
    if (!match) {
      continue;
    }
    const library = String(match[1] || "").trim();
    const rho = Number(match[2]);
    if (!library || !Number.isFinite(rho)) {
      continue;
    }
    seen.set(library, Math.max(0, Math.min(1, rho)));
  }
  for (const [library, rho] of seen.entries()) {
    rows.push({ library, rho });
  }
  rows.sort((a, b) => b.rho - a.rho || a.library.localeCompare(b.library));
  return rows;
}

function clearPlotEmptyState(plot) {
  if (!plot) {
    return;
  }
  if (plot.querySelector(".empty-state")) {
    plot.innerHTML = "";
  }
}

function renderQcLiveProgress(data) {
  const plot = document.getElementById("qc-live-plot");
  const caption = document.getElementById("qc-live-caption");
  const legend = document.getElementById("qc-live-legend");
  if (legend) legend.hidden = true;
  const ambientPlot = document.getElementById("ambient-live-plot");
  const ambientCaption = document.getElementById("ambient-live-caption");
  if (!plot || !caption) {
    return;
  }
  const lines = getStatusLogLines(data);
  const state = extractQcThresholdState(lines);
  const ambientRows = extractAmbientCorrectionState(lines);
  const total = Number.isFinite(state.total) ? state.total : null;
  const qcSkipped = lines.some((line) => /\.\.\.skipping QC: input is already scaled and log-transformed/i.test(line));

  if (qcSkipped && ![state.afterMinGenes, state.afterMinCounts, state.afterMito].some(Number.isFinite)) {
    try {
      Plotly.purge(plot);
    } catch (_) {
      // The skipped-QC notice also works before any plot has been created.
    }
    plot.innerHTML = '<div class="empty-state">QC filtering skipped: the input is already log-normalized. Count thresholds were not applied.</div>';
    caption.textContent = Number.isFinite(total)
      ? `Total detected cells: ${total.toLocaleString()}.`
      : "Input retained without additional QC filtering.";
    renderAmbientCorrectionProgress(ambientPlot, ambientCaption, ambientRows, data);
    return;
  }

  if (!Number.isFinite(total) || total <= 0) {
    try {
      Plotly.purge(plot);
    } catch (_) {
      // Ignore cleanup errors when no Plotly instance exists yet.
    }
    plot.innerHTML = "<div class=\"empty-state\">QC metrics will appear here as filters are applied.</div>";
    caption.textContent = "Live counts parsed from alignment log.";
    renderAmbientCorrectionProgress(ambientPlot, ambientCaption, ambientRows, data);
    return;
  }

  const minGenesThreshold = Number.isFinite(state.minGenesThreshold)
    ? state.minGenesThreshold
    : getQcThresholdInput("min_genes");
  const minCountsThreshold = Number.isFinite(state.minCountsThreshold)
    ? state.minCountsThreshold
    : getQcThresholdInput("min_counts");
  const mitoThreshold = getQcThresholdInput("mit_percent");

  const rows = [];
  if (Number.isFinite(state.afterMinGenes)) {
    const label = Number.isFinite(minGenesThreshold) ? `min genes \u2265 ${minGenesThreshold}` : "min genes filter";
    rows.push({ label, kept: state.afterMinGenes });
  }
  if (Number.isFinite(state.afterMinCounts)) {
    const label = Number.isFinite(minCountsThreshold) ? `min counts \u2265 ${minCountsThreshold}` : "min counts filter";
    rows.push({ label, kept: state.afterMinCounts });
  }
  if (Number.isFinite(state.afterMito)) {
    const label = Number.isFinite(mitoThreshold) ? `mito % \u2264 ${mitoThreshold}` : "mito % filter";
    rows.push({ label, kept: state.afterMito });
  }

  if (!rows.length) {
    try {
      Plotly.purge(plot);
    } catch (_) {
      // Ignore cleanup errors when no Plotly instance exists yet.
    }
    plot.innerHTML = "<div class=\"empty-state\">QC metrics will appear here as filters are applied.</div>";
    caption.textContent = `Total detected cells: ${total.toLocaleString()}.`;
    renderAmbientCorrectionProgress(ambientPlot, ambientCaption, ambientRows, data);
    return;
  }

  const labels = rows.map((row) => row.label);
  const kept = rows.map((row) => Math.max(0, Math.min(total, Number(row.kept) || 0)));
  const filtered = kept.map((value) => Math.max(0, total - value));
  const hasMapped = Number.isFinite(state.mapped);
  if (legend) legend.hidden = false;
  const mappedLegend = document.getElementById("qc-legend-mapped");
  if (mappedLegend) mappedLegend.hidden = !hasMapped;
  const mapped = kept.map((value) => Math.min(value, Math.max(0, state.mapped || 0)));
  const maxLabelLength = labels.reduce((max, value) => Math.max(max, String(value).length), 0);
  const marginLeft = Math.min(210, Math.max(120, 18 + maxLabelLength * 6));

  const traces = [
    {
      type: "bar",
      orientation: "h",
      y: labels,
      x: hasMapped ? kept.map((value, i) => value - mapped[i]) : kept,
      name: "retained",
      marker: { color: "rgba(5, 150, 105, 0.85)" },
      customdata: kept,
      hovertemplate: "%{y}<br>QC retained: %{customdata:,}<extra></extra>",
    },
    {
      type: "bar",
      orientation: "h",
      y: labels,
      x: filtered,
      name: "filtered out",
      marker: { color: "rgba(59, 130, 246, 0.35)" },
      hovertemplate: "%{y}<br>Filtered out: %{x:,}<extra></extra>",
    },
  ];
  if (hasMapped) {
    traces.unshift({
      type: "bar", orientation: "h", y: labels, x: mapped,
      name: "mapped above threshold", marker: { color: "#065f46" },
      hovertemplate: "%{y}<br>Mapped above threshold: %{x:,}<extra></extra>",
    });
  }

  clearPlotEmptyState(plot);
  Plotly.react(
    plot,
    traces,
    {
      barmode: "stack",
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.88)",
      margin: { t: 16, l: marginLeft, r: 16, b: 48 },
      height: 326,
      showlegend: false,
      xaxis: {
        title: { text: "Cells (relative to total detected)" },
        range: [0, total],
        tickformat: ",d",
        showgrid: true,
        gridcolor: "rgba(148,163,184,0.2)",
      },
      yaxis: {
        autorange: "reversed",
      },
    },
    { responsive: true, displayModeBar: false }
  );

  caption.textContent = `Total detected cells: ${total.toLocaleString()}.` + (hasMapped
    ? ` Mapped cells (alignment score \u2265 ${state.alignmentThreshold}): ${state.mapped.toLocaleString()}. Dark green is a subset of QC-retained cells.` : "");
  renderAmbientCorrectionProgress(ambientPlot, ambientCaption, ambientRows, data);
}

function renderAmbientCorrectionProgress(plot, caption, ambientRows, data) {
  if (!plot || !caption) {
    return;
  }
  const ambientSetting = String((((data || {}).qc || {}).ambient_correction || (((currentJobStatus || {}).qc || {}).ambient_correction || "no"))).trim().toLowerCase();
  const ambientEnabled = ambientSetting === "yes";
  plot.style.display = ambientEnabled ? "" : "none";
  caption.style.display = ambientEnabled ? "" : "none";
  if (!ambientEnabled) {
    try {
      Plotly.purge(plot);
    } catch (_) {
      // Ignore cleanup errors when no Plotly instance exists yet.
    }
    plot.innerHTML = "";
    caption.textContent = "";
    return;
  }
  if (!ambientRows.length) {
    try {
      Plotly.purge(plot);
    } catch (_) {
      // Ignore cleanup errors when no Plotly instance exists yet.
    }
    plot.innerHTML = "<div class=\"empty-state\">Ambient RNA correction percentages will appear here when correction is performed.</div>";
    caption.textContent = "No ambient correction percentages reported yet.";
    return;
  }

  const labels = ambientRows.map((row) => row.library);
  const correctedPct = ambientRows.map((row) => Number((row.rho * 100).toFixed(2)));
  const remainingPct = correctedPct.map((value) => Math.max(0, 100 - value));
  const maxLabelLength = labels.reduce((max, value) => Math.max(max, String(value).length), 0);
  const marginLeft = Math.min(210, Math.max(120, 18 + maxLabelLength * 6));

  clearPlotEmptyState(plot);
  Plotly.react(
    plot,
    [
      {
        type: "bar",
        orientation: "h",
        y: labels,
        x: correctedPct,
        name: "ambient correction",
        marker: { color: "rgba(239, 68, 68, 0.8)" },
        hovertemplate: "%{y}<br>Ambient correction: %{x:.1f}%<extra></extra>",
      },
      {
        type: "bar",
        orientation: "h",
        y: labels,
        x: remainingPct,
        name: "uncorrected",
        marker: { color: "rgba(148, 163, 184, 0.22)" },
        hovertemplate: "%{y}<br>Uncorrected remainder: %{x:.1f}%<extra></extra>",
      },
    ],
    {
      barmode: "stack",
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.88)",
      margin: { t: 2, l: marginLeft, r: 16, b: 42 },
      height: Math.max(170, 40 + labels.length * 34),
      xaxis: {
        title: { text: "Ambient RNA correction (%)" },
        range: [0, 100],
        ticksuffix: "%",
        showgrid: true,
        gridcolor: "rgba(148,163,184,0.2)",
      },
      yaxis: {
        autorange: "reversed",
      },
      legend: {
        orientation: "h",
        x: 0.5,
        xanchor: "center",
        y: 1.12,
        yanchor: "bottom",
        traceorder: "normal",
      },
    },
    { responsive: true, displayModeBar: false }
  );
  caption.textContent = `Per-sample ambient RNA correction selected automatically from the alignment log: ${ambientRows.map((row) => `${row.library} ${Math.round(row.rho * 100)}%`).join(" | ")}.`;
}

function buildQcCellSummary(data) {
  const lines = getStatusLogLines(data);
  const qcState = extractQcThresholdState(lines);
  const status = String(data.status || "").trim().toLowerCase();
  const message = String(data.message || "").trim();
  const progress = parseProgressPercent(data.progress);
  if (status === 'uploaded' && message) {
    const input = data.input_memory;
    if (input?.cells) {
      const size = input.matrix_bytes ? ` · ${(input.matrix_bytes / 1024 ** 3).toFixed(1)} GiB of expression data` : "";
      return `Upload complete: ${Number(input.cells).toLocaleString()} cells${size}. ` +
        (input.bounded_h5ad ? "Disk-backed processing selected to conserve RAM." : "Ready to configure QC.") +
        (/exceeds the server/.test(message) ? " The in-memory estimate exceeds the server budget." : "");
    }
    return message;
  }
  // A rerun can still have stage logs from its previous analysis. Show the
  // current queue message before consulting those logs.
  if (status === "queued" && message) {
    return message;
  }
  if (status === "processing" && (message.includes("ICGS3") || message.includes("cellHarmony step"))) {
    return message;
  }
  let alignmentExcluded = null;
  for (const line of lines) {
    const match = line.match(/Applied min_alignment_score=.*?Excluded\s+(\d+)\s+cells,\s+kept\s+(\d+)/i);
    if (match) {
      alignmentExcluded = Number(match[1]);
    }
  }

  const stageMarkers = [
    "Running fastComm receptor-ligand communication analysis.",
    "fastComm analysis complete:",
    "Running rna2adt ADT imputation.",
    "rna2adt ADT imputation complete.",
    "Running rna2lipid lipid imputation.",
    "rna2lipid lipid imputation complete.",
    "Running rna2metabolite imputation.",
    "rna2metabolite imputation complete.",
    "Running rna2lipid (AML) imputation.",
    "rna2lipid (AML) imputation complete.",
    "Running rna2grn imputation.",
    "rna2grn imputation complete.",
    "Ambient RNA correction",
    "ambient RNA correction",
    "ambient correction",
    "Running approximate UMAP placement.",
    "Exporting NetPerspective marker networks.",
    "Identifying cell-state marker genes.",
    "Running cellHarmony_lite pipeline.",
    "Reference metadata loaded.",
  ];
  if (status !== "completed" && status !== "failed") {
    for (let index = lines.length - 1; index >= 0; index -= 1) {
      const line = String(lines[index] || "");
      const matchedStage = stageMarkers.find((marker) => line.includes(marker));
      if (matchedStage) {
        return matchedStage;
      }
      if (line.includes("Aligning cells to reference")) {
        return "Aligning cells to reference...";
      }
      if (line.includes("Normalization steps")) {
        return "Normalizing expression values...";
      }
    }
    if (message) {
      const genericMessages = new Set([
        "Preparing inputs…",
        "Preparing inputs...",
        "Job submitted to worker.",
      ]);
      if (!genericMessages.has(message)) {
        return message;
      }
    }
    if (progress >= 82) {
      return "Running approximate UMAP placement.";
    }
    if (progress >= 78) {
      return "Exporting NetPerspective marker networks.";
    }
    if (progress >= 72) {
      return "Identifying the top 50 unique markers for 100 cells per cell state.";
    }
  }

  if (status === "failed" && message) {
    return `Analysis failed. ${message}`;
  }

  if (status === "completed") {
    if (!referenceRerunPending && !areExploreResultsReady()) {
      return `${currentAnalysisMode === "supervised" ? "Alignment" : "Analysis"} completed. Finalizing Explore results and loading the combined h5ad for interactive viewing...`;
    }
    const duration = data.analysis_duration_seconds;
    const exclusionSuffix =
      alignmentExcluded !== null
        ? ` ${alignmentExcluded.toLocaleString()} cells excluded due to poor alignment.`
        : "";
    if (typeof duration === "number" && Number.isFinite(duration) && duration >= 0) {
      const elapsedSeconds = Math.round(duration);
      return `Analysis completed and results saved in ${elapsedSeconds} seconds.${exclusionSuffix}`;
    }
    return `Analysis completed and results saved.${exclusionSuffix}`.trim();
  }

  const segments = [];
  if (Number.isFinite(qcState.total)) {
    segments.push(`Cells before QC: ${qcState.total.toLocaleString()}`);
  }
  if (Number.isFinite(qcState.afterMinGenes)) {
    segments.push(`After min genes: ${qcState.afterMinGenes.toLocaleString()}`);
  }
  if (Number.isFinite(qcState.afterMinCounts)) {
    segments.push(`After min counts: ${qcState.afterMinCounts.toLocaleString()}`);
  }
  if (Number.isFinite(qcState.afterMito)) {
    segments.push(`After mito filter: ${qcState.afterMito.toLocaleString()}`);
  }

  if (segments.length) {
    return segments.join(" | ");
  }
  if (data.status === "queued" || data.status === "processing") {
    return "QC cell counts will appear here while the analysis runs.";
  }
  return "QC cell counts will appear here while the analysis runs.";
}

async function populateDownloadLinks(jobId, statusData = null) {
  const container = document.getElementById("download-links");
  const generation = explorePayloadCache.generation;
  let data = statusData;
  if (!data) {
    const resp = await fetch(apiPath(`/jobs/${jobId}/status`));
    data = await resp.json();
    if (!resp.ok) {
      return;
    }
  }
  if (generation !== explorePayloadCache.generation || jobId !== getResultsJobId()) return;
  container.innerHTML = "";
  const artifacts = data.artifacts || {};
  const labelMap = {
    assignments: "Download assignments",
    combined_h5ad: "Download combined_h5ad",
    marker_genes_zip: "Download marker genes ZIP",
    unaligned_cells_h5ad: "Download unaligned QC-passed cells (h5ad)",
    imputed_lipids_h5ad: "Download imputed_lipids_h5ad",
    lipid_marker_genes_zip: "Download lipid marker ZIP",
    imputed_lipids_results_zip: "Download Lipids results ZIP",
    imputed_adt_results_zip: "Download ADT results ZIP",
    imputed_metabolite_results_zip: "Download Metabolite results ZIP",
    imputed_lipid_results_zip: "Download Lipid (AML) results ZIP",
    imputed_grn_results_zip: "Download GRN edge results ZIP",
    imputed_grn_tf_results_zip: "Download TF activity results ZIP",
    fastcomm_archive: "Download cell communication ZIP",
    cluster_associations: "Download cluster associations",
    unsupervised_marker_genes_zip: "Download unsupervised marker genes ZIP",
  };
  Object.keys(artifacts).forEach((key) => {
    if (
      key === "umap_coordinates" ||
      key === "model_provenance" ||
      (key === "unaligned_cells_h5ad" && data.analysis_mode === "both") ||
      key === "umap_placeholder_expression" ||
      key === "umap_pdf" ||
      key === "umap_pdf_plain" ||
      key === "imputed_lipids_summary_json" ||
      (key.startsWith("fastcomm_") && key !== "fastcomm_archive")
    ) {
      return;
    }
    const btn = document.createElement("a");
    btn.className = "download-btn";
    btn.href = apiPath(`/jobs/${jobId}/download/${key}`);
    btn.textContent = labelMap[key] || `Download ${key}`;
    container.appendChild(btn);
  });
  if (jobId && data && data.status === "completed") {
    const logBtn = document.createElement("a");
    logBtn.className = "download-btn";
    logBtn.href = apiPath(`/jobs/${jobId}/log`);
    logBtn.textContent = "Download log & methods ZIP";
    container.appendChild(logBtn);
  }
}

function updateDifferentialUi(state) {
  differentialPayloadCache.setIdentity(JSON.stringify([getResultsJobId(), state?.run_id, state?.status, state?.config]));
  if (currentDifferentialState?.run_id !== state?.run_id ||
      currentDifferentialState?.config?.modality !== state?.config?.modality) {
    ++differentialVisualizationRequest;
    ++differentialDetailRequest;
    currentDifferentialGene = "";
    clearDifferentialGeneFilter();
  }
  currentDifferentialState = state;
  updateAnalysisRunControl();
  const panel = document.getElementById("differential-panel");
  const emptyState = document.getElementById("differential-tab-empty");
  const resultsView = document.getElementById("differential-results-view");
  const intro = document.getElementById("differential-intro");
  const populationSelect = document.getElementById("differential-population");
  const modalityField = document.getElementById("differential-modality-field");
  const modalitySelect = document.getElementById("differential-modality");
  const sampleFieldSelect = document.getElementById("differential-sample-field");
  const group1Select = document.getElementById("differential-group1");
  const group2Select = document.getElementById("differential-group2");
  const comparisonField = document.getElementById("differential-comparison-type-field");
  const comparisonSelect = document.getElementById("differential-comparison-type");
  const runBtn = document.getElementById("differential-run-btn");
  const progress = state ? state.progress || 0 : 0;
  const message = document.getElementById("differential-message");
  const archiveLink = document.getElementById("differential-archive-link");
  const logLink = document.getElementById("differential-log-link");
  const vizModeSelect = document.getElementById("differential-viz-mode");
  const detailTitle = document.getElementById("differential-detail-title");

  const enabled = Boolean(state && state.enabled);
  const config = (state && state.config) || {};
  const populationOptions = (state && state.population_columns) || [];
  let completedField = document.getElementById("differential-completed-field");
  if (!completedField) {
    completedField = document.createElement("label");
    completedField.id = "differential-completed-field";
    completedField.className = "field";
    completedField.innerHTML = '<span>Completed comparison</span><select id="differential-completed-run"></select>';
    panel.prepend(completedField);
    document.getElementById("differential-completed-run").addEventListener("change", async (event) => {
      if (!event.target.value) return;
      event.target.disabled = true;
      try { await selectCompletedDifferential(event.target.value); }
      finally { event.target.disabled = false; }
    });
  }
  const completed = (state && state.completed_comparisons) || [];
  completedField.classList.toggle("hidden", !completed.length || Boolean(window.__SCALABLE_VIEWER__));
  populateCompletedDifferentialChoices(document.getElementById("differential-completed-run"), state, populationOptions);
  document.getElementById("differential-completed-run").disabled = ["queued", "processing"].includes(state && state.status);
  const modalityOptions = (state && state.modalities) || [{ id: "rna", label: "RNA", feature_label: "gene" }];
  const sampleFieldOptions = (state && state.sample_fields) || [];
  const sampleValuesMap = (state && state.sample_values) || {};
  const optionHasValue = (options, value) => {
    const target = String(value || "").trim();
    return Boolean(target) && (options || []).some((optionData) => String(optionData.value || "").trim() === target);
  };
  const differentialRunning = state && (state.status === "queued" || state.status === "processing");
  const currentPopulationValue = populationSelect.value;
  const currentModalityValue = normalizeModalityId(modalitySelect.value || "rna");
  const currentSampleFieldValue = sampleFieldSelect.value;
  const selectedModality = (
    (differentialRunning && modalityOptions.some((entry) => normalizeModalityId(entry.id) === currentModalityValue) && currentModalityValue)
      || normalizeModalityId(config.modality || (state && state.default_modality) || "rna")
  );
  const featureLabel = String(((modalityOptions.find((entry) => normalizeModalityId(entry.id) === selectedModality) || {}).feature_label) || "gene");
  const selectedPopulation = (
    (differentialRunning && optionHasValue(populationOptions, currentPopulationValue) && currentPopulationValue)
      || config.population_col
      || (state && state.default_population_col)
      || ""
  );
  const selectedSampleField = (
    (differentialRunning && optionHasValue(sampleFieldOptions, currentSampleFieldValue) && currentSampleFieldValue)
      || config.sample_field
      || (state && state.default_sample_field)
      || ""
  );
  populateSingleSelect(modalitySelect, modalityOptions.map((entry) => ({ value: entry.id, label: entry.label })), selectedModality);
  modalityField.classList.toggle("hidden", modalityOptions.length <= 1);
  populateSingleSelect(sampleFieldSelect, sampleFieldOptions, selectedSampleField);
  const sampleValues = sampleValuesMap[sampleFieldSelect.value] || [];
  const comparisonTypes = (state && state.comparison_types) || ["cells"];
  const showComparisonType = comparisonTypes.includes("pseudobulk");
  const selectedSamples = new Set([...(config.group1_samples || []), ...(config.group2_samples || [])]);
  const defaultComparisonType = (selectedSamples.size || sampleValues.length) > 5 ? "pseudobulk" : "cells";
  const selectedComparisonType = showComparisonType && comparisonTypes.includes(config.comparison_type || defaultComparisonType)
    ? (config.comparison_type || defaultComparisonType) : "cells";
  const showPanel = Boolean(state && state.enabled && populationOptions.length && sampleFieldOptions.length);

  panel.classList.toggle("hidden", !showPanel);

  populateSingleSelect(populationSelect, populationOptions, selectedPopulation);
  populateMultiSelect(group1Select, sampleValues, config.group1_samples || []);
  populateMultiSelect(group2Select, sampleValues, config.group2_samples || []);
  comparisonField.classList.toggle("hidden", !showComparisonType);
  Array.from(comparisonSelect.options).forEach((option) => {
    option.hidden = !comparisonTypes.includes(option.value);
    option.disabled = !comparisonTypes.includes(option.value);
  });
  comparisonSelect.value = selectedComparisonType;

  const disableInputs = !enabled || !populationOptions.length || !sampleFieldOptions.length;
  populationSelect.disabled = disableInputs;
  modalitySelect.disabled = disableInputs || modalityOptions.length <= 1;
  sampleFieldSelect.disabled = disableInputs;
  group1Select.disabled = disableInputs;
  group2Select.disabled = disableInputs;
  comparisonSelect.disabled = disableInputs || !showComparisonType;
  runBtn.disabled = disableInputs;

  document.getElementById("differential-progress").style.width = `${progress}%`;
  document.getElementById("differential-progress-label").textContent = `${progress}%`;

  if (!state) {
    modalityField.classList.add("hidden");
    if (emptyState) {
      emptyState.textContent = "Available after alignment completes for jobs with two or more samples.";
      emptyState.classList.remove("hidden");
    }
    if (resultsView) {
      resultsView.classList.add("hidden");
    }
    intro.textContent = "Available after alignment completes for jobs with two or more samples.";
    message.textContent = "Differential analysis is enabled when the job contains two or more samples.";
    archiveLink.classList.add("hidden");
    logLink.classList.add("hidden");
    resetDifferentialResults();
    setResultMode("baseline");
    return;
  }

  if (!showPanel) {
    modalityField.classList.add("hidden");
    if (emptyState) {
      emptyState.textContent = "Differential gene analyses between biological groups (i.e., disease versus controls) are only enabled when two or more samples (multiple h5 files or a single h5ad) are uploaded for the job.";
      emptyState.classList.remove("hidden");
    }
    if (resultsView) {
      resultsView.classList.add("hidden");
    }
    archiveLink.classList.add("hidden");
    logLink.classList.add("hidden");
    resetDifferentialResults();
    setResultMode("baseline");
    return;
  }

  if (emptyState) {
    emptyState.classList.add("hidden");
  }

  intro.textContent = enabled
    ? currentAnalysisMode === "existing" ? `Perform cell-state differential ${featureLabel} analysis using the supplied annotations. All selected cells are retained; no native assignment score or random sampling is assumed.` : `Perform cell-state differential ${featureLabel} analysis. New comparisons select up to 500 cells per cell state per sample by highest assignment score: reference alignment for Supervised/Both, ICGS3 SVM for Unsupervised. Equal scores use barcode order. Groups below the cap retain all cells.`
    : "Differential analysis is only enabled when two or more samples were uploaded for the job.";
  if (detailTitle) {
    detailTitle.textContent = selectedModality === "grn"
      ? "GRN Detail"
      : (featureLabel === "lipid" ? "Lipid Detail" : "Gene Detail");
  }

  let statusMessage = state.message || "";
  if (state.status === "completed" && !state.go_terms_included && (state.visualization_modes || []).some((entry) => entry.value === "go")) {
    statusMessage += " GO terms were not available for this run.";
  }
  message.textContent = statusMessage;

  const currentVizMode = vizModeSelect.value;
  const visualizationModes = [...(state.visualization_modes || [])];
  if (crossPathwayContexts.differential?.jobId === getResultsJobId() && crossPathwayContexts.differential?.contrast === state.run_id)
    visualizationModes.push({value:"integrated_cross_pathway",label:"Pathway (cross-modality)"});
  vizModeSelect.innerHTML = "";
  visualizationModes.forEach((entry) => {
    const option = document.createElement("option");
    option.value = entry.value;
    option.textContent = entry.label;
    if (entry.value === currentVizMode) {
      option.selected = true;
    }
    vizModeSelect.appendChild(option);
  });
  if (!vizModeSelect.value && visualizationModes.length) {
    vizModeSelect.value = visualizationModes[0].value;
  }

  if (state.status === "completed" && state.archive_url) {
    archiveLink.href = state.archive_url;
    archiveLink.classList.remove("hidden");
  } else {
    archiveLink.classList.add("hidden");
  }
  if (loadedResultsJobId && state && state.status === "completed") {
    logLink.href = apiPath(`/jobs/${loadedResultsJobId}/log`);
    logLink.classList.remove("hidden");
  } else {
    logLink.classList.add("hidden");
  }

  if (state.status === "completed") {
    setResultMode("differential");
    if ((state.result_populations || []).length) {
      renderDifferentialResults(state);
    } else {
      resetDifferentialResults();
      renderDifferentialEmpty(
        `Differential analysis completed, but no significant DE ${featureLabel}s were available for the selected comparison.`
      );
    }
  } else {
    resetDifferentialResults();
    setResultMode("baseline");
  }
}

function populateSingleSelect(element, options, selectedValue) {
  const currentValue = selectedValue || element.value;
  element.innerHTML = "";
  options.forEach((optionData) => {
    const option = document.createElement("option");
    option.value = optionData.value;
    option.textContent = optionData.n_categories
      ? `${optionData.label} (${optionData.n_categories})`
      : optionData.label;
    if (option.value === currentValue) {
      option.selected = true;
    }
    element.appendChild(option);
  });
}

function populateMultiSelect(element, values, selectedValues) {
  const wanted = new Set(selectedValues || []);
  const existingSelections = wanted.size ? wanted : new Set(getMultiSelectValues(element));
  element.innerHTML = "";
  values.forEach((value) => {
    const option = document.createElement("option");
    option.value = value;
    option.textContent = value;
    option.selected = existingSelections.has(value);
    element.appendChild(option);
  });
}

function initToggleMultiSelect(element) {
  if (!element || element.dataset.toggleMultiSelectBound === "true") {
    return;
  }
  element.dataset.toggleMultiSelectBound = "true";
  element.addEventListener("mousedown", (event) => {
    const target = event.target;
    if (!(target instanceof HTMLOptionElement)) {
      return;
    }
    event.preventDefault();
    if (element.disabled) {
      return;
    }
    target.selected = !target.selected;
    element.focus();
    element.dispatchEvent(new Event("change", { bubbles: true }));
  });
}

function getMultiSelectValues(element) {
  return Array.from(element.selectedOptions).map((option) => option.value);
}

function renderDifferentialResults(state) {
  syncDifferentialPopulationSelect(state);
  updateDifferentialDownloadButton();
  loadDifferentialVisualization();
}

function differentialPopulationsForMode(state, mode) {
  const mapping = (state && state.visualization_populations) || {};
  const values = mapping[mode] || [];
  return values.filter((value, index) => value && values.indexOf(value) === index);
}

function syncDifferentialPopulationSelect(state) {
  syncDifferentialGeneFilterLabel();
  const populationSelect = document.getElementById("differential-result-population");
  const mode = document.getElementById("differential-viz-mode").value;
  const populations = differentialPopulationsForMode(state, mode);
  // The counts chart draws every cell state, so neither the state select nor the
  // one-gene filter applies to it.
  populationSelect.classList.toggle("hidden", mode === "summary");
  const filterInput = differentialGeneFilterInput();
  if (filterInput) {
    filterInput.classList.toggle("hidden", mode === "summary" || mode.startsWith("integrated_"));
  }
  const fallbackPopulation = state.default_result_population || "";
  const wantedPopulation = currentDifferentialPopulation || populationSelect.value || fallbackPopulation;
  populationSelect.innerHTML = "";
  // The volcano covers every cell state the differential tested, read from the sample
  // pseudobulks. The detail violin draws this atlas's released replicate unit, which
  // covers fewer states: the COPD atlas releases 50 metacell states of the 81 tested.
  // Marking the difference stops a reader picking a state whose distribution cannot be
  // drawn, which is why "Deuterosomal" looked broken.
  populations.forEach((population) => {
    const option = document.createElement("option");
    option.value = population;
    option.textContent = (replicateStates && !replicateStates.has(population))
      ? `${population} (no replicates)`
      : population;
    if (population === wantedPopulation) {
      option.selected = true;
    }
    populationSelect.appendChild(option);
  });
  populationSelect.disabled = populations.length === 0;
  if (!populationSelect.value && populations.length) {
    populationSelect.value = populations[0];
  }
  if (!populations.includes(populationSelect.value)) {
    populationSelect.value = populations[0] || "";
  }
  currentDifferentialPopulation = populationSelect.value || "";
}

// ---------------------------------------------------------------------------------
// Differential gene filter
//
// The box beside the cell-state select takes ONE gene. That gene resolves to a gene
// SET: the gene itself plus every gene directly connected to it in the interaction
// network of the selected cell state, the network `/differential/interactive/network`
// already serves. Every view is then restricted to that set - Heatmap rows, Volcano
// points, GO terms that overlap it, and the Network subgraph. One set, four views.
//
// The set is built from the network payload, never from a new statistic. When the gene
// has no edge in that cell state, or the cell state has no network, the set is the gene
// alone and the note under the controls says so.
// ---------------------------------------------------------------------------------

function differentialGeneFilterInput() {
  return document.getElementById("differential-gene-filter");
}

// scALABLE runs the Differential tab on five modalities. RNA names a gene, ADT names a
// protein, GRN names a TF. The filter box and its note follow the modality's own noun.
function differentialFeatureNoun() {
  return String((currentDifferentialState && currentDifferentialState.feature_label) || "gene");
}

function syncDifferentialGeneFilterLabel() {
  const input = differentialGeneFilterInput();
  if (!input) {
    return;
  }
  const noun = differentialFeatureNoun();
  input.placeholder = `Filter by ${noun}`;
  input.setAttribute(
    "aria-label",
    `Filter the differential view to one ${noun} and the ${noun}s it interacts with`,
  );
}

function setDifferentialGeneFilterNote(message) {
  const note = document.getElementById("differential-gene-filter-note");
  if (!note) {
    return;
  }
  const text = String(message || "").trim();
  note.textContent = text;
  note.classList.toggle("hidden", !text);
}

function setDifferentialGeneFilterOptions(genes) {
  const datalist = document.getElementById("differential-gene-filter-options");
  if (!datalist) {
    return;
  }
  const unique = Array.from(new Set((genes || []).map((gene) => String(gene || "").trim()).filter(Boolean)));
  unique.sort((left, right) => left.localeCompare(right));
  datalist.innerHTML = "";
  unique.forEach((gene) => {
    const option = document.createElement("option");
    option.value = gene;
    datalist.appendChild(option);
  });
}

// The autocomplete universe is the genes of the view now loaded, so any gene offered
// always yields a non-empty result.
function differentialPayloadGenes(mode, payload) {
  if (!payload) {
    return [];
  }
  if (mode === "heatmap") {
    return (payload.rows || []).map((row) => row.gene);
  }
  if (mode === "volcano") {
    return (payload.points || []).map((point) => point.gene);
  }
  if (mode === "network") {
    return (payload.elements || [])
      .filter((element) => element && element.data && element.data.id && !element.data.source)
      .map((element) => element.data.id);
  }
  if (mode === "go") {
    const genes = [];
    (payload.terms || []).forEach((term) => {
      (term.overlap_genes || []).forEach((gene) => genes.push(gene));
    });
    return genes;
  }
  if (mode === "table") {
    // Cell communication: the features are the ligands and the receptors.
    const genes = [];
    (payload.rows || []).forEach((row) => {
      if (row.ligand) genes.push(row.ligand);
      if (row.receptor) genes.push(row.receptor);
    });
    return genes;
  }
  return [];
}

// The ligands and receptors one cell-communication edge carries. The payload states them
// on the edge itself and repeats them inside `top_interactions`, so both are read.
function communicationEdgeFeatures(data) {
  const features = [];
  if (data.ligand) features.push(String(data.ligand));
  if (data.receptor) features.push(String(data.receptor));
  (data.top_interactions || []).forEach((entry) => {
    if (entry && entry.ligand) features.push(String(entry.ligand));
    if (entry && entry.receptor) features.push(String(entry.receptor));
  });
  return features;
}

function communicationRowMatches(row, geneFilter) {
  if (!geneFilter) {
    return true;
  }
  return geneFilter.genes.has(String(row.ligand || ""))
    || geneFilter.genes.has(String(row.receptor || ""));
}

// A cell-communication view has no gene-gene network behind it, so the filter never
// expands to interacting genes there. The note must say what it did match.
function describeCommunicationGeneFilter(geneFilter, population, kept, total, noun) {
  if (!geneFilter) {
    return "";
  }
  return `Filtered to interactions using ${geneFilter.gene} as ligand or receptor: `
    + `${kept} of ${total} ${noun} shown.`;
}

async function differentialNetworkAdjacency(jobId, population) {
  const generation = differentialNetworkAdjacencyCache.generation;
  const resultGeneration = explorePayloadCache.generation;
  const runId = currentDifferentialState?.run_id;
  const key = JSON.stringify([jobId, runId, differentialFeatureModality(), population]);
  const cached = differentialNetworkAdjacencyCache.get(key);
  if (cached) return cached;
  if (differentialNetworkRequests.has(key)) return differentialNetworkRequests.get(key);
  const request = (async () => {
    let payload = null;
    try {
      payload = await fetchDifferentialJson(
        apiPath(`/jobs/${jobId}/differential/interactive/network?population=${encodeURIComponent(population)}`),
      );
    } catch (error) {
      payload = null;
    }
    const adjacency = new Map();
    const geneNetwork = Boolean(payload) && payload.network_type !== "cell_communication_diff";
    if (geneNetwork) {
      (payload.elements || []).forEach((element) => {
        const data = element && element.data ? element.data : null;
        if (!data) {
          return;
        }
        if (data.source && data.target) {
          const source = String(data.source);
          const target = String(data.target);
          if (!adjacency.has(source)) adjacency.set(source, new Set());
          if (!adjacency.has(target)) adjacency.set(target, new Set());
          adjacency.get(source).add(target);
          adjacency.get(target).add(source);
        } else if (data.id) {
          const node = String(data.id);
          if (!adjacency.has(node)) adjacency.set(node, new Set());
        }
      });
    }
    const entry = { adjacency, geneNetwork, available: Boolean(payload) && adjacency.size > 0 };
    // Cache successful empty networks too, but retry transient HTTP failures. The
    // estimate covers Map/Set overhead and every retained gene/edge, without caps
    // on the contents of the requested network.
    if (payload && generation === differentialNetworkAdjacencyCache.generation
        && resultGeneration === explorePayloadCache.generation && runId === currentDifferentialState?.run_id
        && jobId === getResultsJobId()) {
      let bytes = 256;
      for (const [gene, partners] of adjacency) {
        bytes += 128 + gene.length * 4;
        for (const partner of partners) bytes += 64 + partner.length * 4;
      }
      differentialNetworkAdjacencyCache.put(key, entry, bytes);
    }
    return entry;
  })();
  differentialNetworkRequests.set(key, request);
  try { return await request; }
  finally { if (differentialNetworkRequests.get(key) === request) differentialNetworkRequests.delete(key); }
}

// Returns null when no gene is typed, so every render path stays unfiltered by default.
async function resolveDifferentialGeneFilter(jobId, population) {
  const gene = String(currentDifferentialGeneFilter || "").trim();
  if (!gene) {
    return null;
  }
  const entry = await differentialNetworkAdjacency(jobId, population);
  const genes = new Set([gene]);
  let neighbours = 0;
  if (entry.geneNetwork && entry.adjacency.has(gene)) {
    entry.adjacency.get(gene).forEach((partner) => {
      genes.add(partner);
      neighbours += 1;
    });
  }
  return {
    gene,
    genes,
    neighbours,
    inNetwork: entry.geneNetwork && entry.adjacency.has(gene),
    geneNetwork: entry.geneNetwork,
    networkAvailable: entry.available,
  };
}

function describeDifferentialGeneFilter(filter, population, kept, total, noun) {
  if (!filter) {
    return "";
  }
  const feature = differentialFeatureNoun();
  const scope = filter.inNetwork
    ? `${filter.gene} + ${filter.neighbours} interacting ${feature}${filter.neighbours === 1 ? "" : "s"}`
    : (filter.networkAvailable
      ? `${filter.gene} alone (no interaction edge in ${population})`
      : `${filter.gene} alone (no interaction network for ${population})`);
  return `Filtered to ${scope}: ${kept} of ${total} ${noun} shown.`;
}

function clearDifferentialGeneFilter() {
  currentDifferentialGeneFilter = "";
  differentialNetworkAdjacencyCache.clear();
  differentialNetworkRequests.clear();
  const input = differentialGeneFilterInput();
  if (input) {
    input.value = "";
    input.classList.remove("filter-active", "filter-unmatched");
  }
  setDifferentialGeneFilterNote("");
  setDifferentialGeneFilterOptions([]);
}

function markDifferentialGeneFilterMatched(matched) {
  const input = differentialGeneFilterInput();
  if (!input) {
    return;
  }
  const active = Boolean(String(currentDifferentialGeneFilter || "").trim());
  input.classList.toggle("filter-active", active && matched);
  input.classList.toggle("filter-unmatched", active && !matched);
}


const crossPathwayContexts = {};
async function openCrossPathway(row, spec) {
  const jobId = getResultsJobId();
  const generation = explorePayloadCache.generation;
  const mode = "integrated_cross_pathway";
  const context = {...spec, id:row.id, jobId, crossModal:true, kind:"integrated_pathway"};
  const setOption = (id, value, label) => {
    const select = document.getElementById(id);
    if (![...select.options].some(o=>o.value === value)) select.add(new Option(label || value,value));
    select.value=value;
  };
  if (spec.source === "differential") {
    const selected = await selectCompletedDifferential(spec.contrast);
    if (!selected || generation !== explorePayloadCache.generation || jobId !== getResultsJobId()
        || currentDifferentialState?.run_id !== spec.contrast) return;
    crossPathwayContexts.differential=context;
    setOption("differential-viz-mode", mode, "Pathway (cross-modality)");
    setOption("differential-result-population", spec.cell_state);
    document.querySelector('[data-tab="differential"]')?.click();
    await loadDifferentialVisualization();
  } else {
    crossPathwayContexts.marker=context;
    updateExpressionModeOptions();
    setOption("viz1-mode",mode,"Pathway (cross-modality)");
    updateExpressionModeOptions();
    setOption("viz1-marker-population",spec.cell_state);
    document.querySelector('[data-tab="explore"]')?.click();
    await loadVisualizationPanel("viz1");
  }
}

function integratedOptions(jobId, kind, cellState, modality, source="differential") {
  return {jobId,kind,cell_state:cellState,modality,source,externalPdf:true,availableModalities:availableModalities().map(m=>m.id),
    contrast: window.__SCALABLE_VIEWER__?.contrast || currentDifferentialState?.run_id || "",apiPath,
    ...(kind === "integrated_cross_pathway" ? {...crossPathwayContexts[source], cell_state:cellState} : {}),
    onFeature: (gene, kind) => {
      const panel="viz1",mod=document.getElementById("viz1-modality");
      if(mod && [...mod.options].some(o=>o.value===kind))mod.value=kind;
      updateExpressionModeOptions();document.getElementById("viz1-mode").value="expression_umap";
      setPanelGeneValue(panel,gene);
      document.querySelector('[data-tab="explore"]')?.click();loadVisualizationPanel(panel);
    }};
}

async function loadDifferentialVisualization() {
  const request = ++differentialVisualizationRequest;
  ++differentialDetailRequest;
  const state = currentDifferentialState;
  const plotEmpty = document.getElementById("differential-plot-empty");
  const jobId = document.getElementById("results-job-id").value.trim();
  const generation = explorePayloadCache.generation;
  const population = document.getElementById("differential-result-population").value;
  const mode = document.getElementById("differential-viz-mode").value;
  const isCurrent = () => request === differentialVisualizationRequest
    && generation === explorePayloadCache.generation && state?.run_id === currentDifferentialState?.run_id
    && jobId === getResultsJobId() && mode === document.getElementById("differential-viz-mode").value
    && population === document.getElementById("differential-result-population").value;
  await ensureFeatureAnnotations(jobId);
  if (!isCurrent()) return;
  if (!state || state.status !== "completed") {
    resetDifferentialResults();
    return;
  }

  const integratedMode=mode.startsWith("integrated_");
  document.getElementById("differential-results-view").classList.toggle("show-integrated",integratedMode);
  if(!integratedMode)document.getElementById("differential-plot-area")._integratedDispose?.();
  updateDifferentialDownloadButton();

  // The counts chart draws every cell state at once, so it needs no selected state.
  if (mode === "summary") {
    updateDifferentialDownloadButton();
    try {
      const summary = await fetchDifferentialJson(apiPath(`/jobs/${jobId}/differential/interactive/summary`));
      if (!isCurrent()) return;
      renderDifferentialSummary(summary);
      setDifferentialGeneFilterOptions([]);
      resetDifferentialGeneDetail();
    } catch (err) {
      if (!isCurrent()) return;
      destroyDifferentialNetwork();
      renderDifferentialEmpty(err.message || "Unable to load the differential counts.");
      plotEmpty.classList.remove("hidden");
    }
    return;
  }
  if (!population) {
    renderDifferentialEmpty(`No ${mode} data are available for this differential run.`);
    resetDifferentialGeneDetail();
    return;
  }

  currentDifferentialPopulation = population;
  if(mode.startsWith("integrated_")) {
    destroyDifferentialNetwork();resetDifferentialGeneDetail();
    const host=document.getElementById("differential-plot-area");
    try {Plotly.purge(host);} catch(e) {}
    host.classList.remove("hidden");plotEmpty.classList.add("hidden");
    await ScalableIntegrated.mount(host,integratedOptions(jobId,mode,population,state.config?.modality || state.modality || "rna"));
    return;
  }
  updateDifferentialDownloadButton();
  try {
    let payload = null;
    const geneFilter = await resolveDifferentialGeneFilter(jobId, population);
    if (!isCurrent()) return;
    if (mode === "heatmap") {
      payload = await fetchDifferentialJson(apiPath(`/jobs/${jobId}/differential/interactive/heatmap?population=${encodeURIComponent(population)}`));
      if (!isCurrent()) return;
      renderDifferentialHeatmap(payload, geneFilter);
    } else if (mode === "volcano") {
      payload = await fetchDifferentialJson(apiPath(`/jobs/${jobId}/differential/interactive/volcano?population=${encodeURIComponent(population)}`));
      if (!isCurrent()) return;
      renderDifferentialVolcano(payload, geneFilter);
    } else if (mode === "network") {
      payload = await fetchDifferentialJson(apiPath(`/jobs/${jobId}/differential/interactive/network?population=${encodeURIComponent(population)}`));
      if (!isCurrent()) return;
      renderDifferentialNetwork(payload, geneFilter);
    } else if (mode === "table") {
      payload = await fetchDifferentialJson(apiPath(`/jobs/${jobId}/differential/interactive/table?population=${encodeURIComponent(population)}`));
      if (!isCurrent()) return;
      renderDifferentialCommunicationTable(payload, geneFilter);
    } else if (mode === "go") {
      payload = await fetchDifferentialJson(apiPath(`/jobs/${jobId}/differential/interactive/go?population=${encodeURIComponent(population)}`));
      if (!isCurrent()) return;
      renderDifferentialGo(payload, geneFilter);
    }
    const availableGenes = differentialPayloadGenes(mode, payload);
    setDifferentialGeneFilterOptions(availableGenes);
    const payloadDefaultGene = (payload && payload.default_gene) || "";
    // A feature carried over from another modality does not exist in this one, so the
    // detail fetch failed and the panel fell back to "Select a <feature> from the
    // differential view". Switching RNA -> ADT kept an RNA gene and emptied the panel.
    // Treat a carried-over feature as stale so the payload's own default is used, which
    // the server sets to the top result by p-value.
    if (currentDifferentialGene && Array.isArray(availableGenes) && availableGenes.length
        && !availableGenes.some((g) => String(g) === String(currentDifferentialGene))) {
      currentDifferentialGene = "";
    }
    const isCellCommunicationMode = mode === "network" || mode === "table";
    let staleGene = "";
    if (isCellCommunicationMode && currentDifferentialGene) {
      const receiverPart = currentDifferentialGene.split(":")[0].split("->").slice(-1)[0] || "";
      if (receiverPart && receiverPart !== population) {
        staleGene = currentDifferentialGene;
      }
    }
    const nextGene = (staleGene ? "" : currentDifferentialGene) || payloadDefaultGene || "";
    if (nextGene) {
      currentDifferentialGene = nextGene;
      let defaultFeature = "";
      if (isCellCommunicationMode) {
        if (mode === "table" && Array.isArray(payload && payload.rows) && payload.rows.length) {
          const targetRow = payload.rows.find((row) => String(row.gene || "") === nextGene) || payload.rows[0];
          const ligand = targetRow && targetRow.ligand ? String(targetRow.ligand) : "";
          const receptor = targetRow && targetRow.receptor ? String(targetRow.receptor) : "";
          const role = currentDifferentialFeatureRole === "receptor" && receptor ? "receptor" : "ligand";
          defaultFeature = role === "ligand" ? (ligand || receptor) : (receptor || ligand);
          currentDifferentialFeatureRole = role;
        } else if (mode === "network" && Array.isArray(payload && payload.elements)) {
          for (const element of payload.elements) {
            const data = element && element.data ? element.data : null;
            if (!data || !data.source) continue;
            const tops = data.top_interactions || [];
            const match = tops.find((entry) => String(entry.gene || "") === nextGene);
            if (match) {
              const ligand = String(match.ligand || "");
              const receptor = String(match.receptor || "");
              const role = currentDifferentialFeatureRole === "receptor" && receptor ? "receptor" : "ligand";
              defaultFeature = role === "ligand" ? (ligand || receptor) : (receptor || ligand);
              currentDifferentialFeatureRole = role;
              break;
            }
          }
        }
      }
      await loadDifferentialGeneDetail(nextGene, population, defaultFeature ? { feature: defaultFeature } : undefined);
    } else {
      resetDifferentialGeneDetail();
    }
  } catch (err) {
    if (!isCurrent()) return;
    destroyDifferentialNetwork();
    renderDifferentialEmpty(err.message || "Unable to load the differential visualization.");
    plotEmpty.classList.remove("hidden");
  }
}

async function fetchDifferentialJson(url) {
  return differentialPayloadCache.fetch(url);
}

// The two bar colours, read from the reference figure Nathan supplied.
const DEG_COUNT_UP_COLOR = "#C75252";
const DEG_COUNT_DOWN_COLOR = "#7CC7E9";

// The first view of the Differential workspace: how many features the run called up
// and called down in each cell state. Down and up share one row, down to the left of
// zero and up to the right. Clicking either bar opens that cell state in the Volcano.
function renderDifferentialSummary(payload) {
  destroyDifferentialNetwork();
  const plot = document.getElementById("differential-plot-area");
  const rows = payload.rows || [];
  setDifferentialGeneFilterNote("");
  markDifferentialGeneFilterMatched(true);
  if (!rows.length) {
    renderDifferentialEmpty("No differential counts were found for this comparison.");
    return;
  }
  // Plotly draws the first category at the bottom of a horizontal bar axis, so the
  // array is reversed to put the first cell state of the lineage order on top.
  const ordered = rows.slice().reverse();
  const labels = ordered.map((row) => String(row.population));
  const upValues = ordered.map((row) => Number(row.up) || 0);
  const downValues = ordered.map((row) => -(Number(row.down) || 0));
  const featureLabel = String(payload.feature_label || "gene");
  const limit = Math.max(1, Number(payload.max_count) || 1);
  const height = Math.max(360, Math.min(2400, rows.length * 26 + 150));
  // Absolute tick labels: the sign of a bar only says which side of zero it is on.
  // About four ticks per side, on a 1/2/5 x 10^k step.
  const tickTarget = Math.max(1, limit / 4);
  const tickExponent = Math.floor(Math.log10(tickTarget));
  let tickStep = Math.pow(10, tickExponent);
  for (const multiple of [1, 2, 5, 10]) {
    tickStep = multiple * Math.pow(10, tickExponent);
    if (tickStep >= tickTarget) break;
  }
  const tickCount = Math.ceil(limit / tickStep);
  const tickVals = [];
  for (let index = -tickCount; index <= tickCount; index += 1) {
    tickVals.push(index * tickStep);
  }
  plot.classList.remove("hidden");
  document.getElementById("differential-plot-empty").classList.add("hidden");
  Plotly.newPlot(
    plot,
    [
      {
        type: "bar",
        orientation: "h",
        name: "Upregulated",
        x: upValues,
        y: labels,
        marker: { color: DEG_COUNT_UP_COLOR },
        customdata: ordered.map((row) => [row.up, row.down]),
        hovertemplate: `%{y}<br>%{customdata[0]} up ${featureLabel}s<extra></extra>`,
      },
      {
        type: "bar",
        orientation: "h",
        name: "Downregulated",
        x: downValues,
        y: labels,
        marker: { color: DEG_COUNT_DOWN_COLOR },
        customdata: ordered.map((row) => [row.up, row.down]),
        hovertemplate: `%{y}<br>%{customdata[1]} down ${featureLabel}s<extra></extra>`,
      },
    ],
    {
      barmode: "relative",
      bargap: 0.35,
      title: `${payload.case_label || "Group 1"} versus ${payload.control_label || "Group 2"}`,
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.94)",
      height,
      margin: { t: 56, l: 170, r: 30, b: 60 },
      legend: { orientation: "h", x: 1, xanchor: "right", y: 1.06 },
      xaxis: {
        title: `Number of differential ${featureLabel}s`,
        range: [-limit * 1.08, limit * 1.08],
        zeroline: true,
        zerolinecolor: "#000000",
        zerolinewidth: 1,
        tickvals: tickVals,
        ticktext: tickVals.map((value) => String(Math.abs(value))),
      },
      yaxis: { automargin: true, tickfont: { size: 11 }, type: "category" },
    },
    { responsive: true }
  );
  plot.on("plotly_click", (event) => {
    const state = event?.points?.[0]?.y;
    if (!state) {
      return;
    }
    jumpToDifferentialVolcano(String(state));
  });
}

// Selecting a cell state in the counts chart opens that state in the Volcano view.
function jumpToDifferentialVolcano(population) {
  const populationSelect = document.getElementById("differential-result-population");
  const modeSelect = document.getElementById("differential-viz-mode");
  currentDifferentialPopulation = population;
  currentDifferentialGene = "";
  modeSelect.value = "volcano";
  syncDifferentialPopulationSelect(currentDifferentialState);
  if (populationSelect.value !== population) {
    const known = Array.from(populationSelect.options).some((option) => option.value === population);
    if (!known) {
      renderDifferentialEmpty(`The volcano view holds no result for ${population}.`);
      return;
    }
    populationSelect.value = population;
    currentDifferentialPopulation = population;
  }
  updateDifferentialDownloadButton();
  loadDifferentialVisualization();
}

function renderDifferentialHeatmap(payload, geneFilter = null, options = {}) {
  const detached = Boolean(options.targetId);
  if (!detached) destroyDifferentialNetwork();
  const plot = document.getElementById(options.targetId || "differential-plot-area");
  const allRows = payload.rows || [];
  const rows = geneFilter ? allRows.filter((row) => geneFilter.genes.has(String(row.gene))) : allRows;
  if (!detached) setDifferentialGeneFilterNote(
    describeDifferentialGeneFilter(geneFilter, payload.population, rows.length, allRows.length, "rows"),
  );
  if (!detached) markDifferentialGeneFilterMatched(rows.length > 0);
  if (!rows.length) {
    if (detached) {plot.textContent = `No rows were retained for ${payload.population}.`; return;}
    renderDifferentialEmpty(
      geneFilter
        ? `No heatmap row for ${geneFilter.gene} or its interacting genes in ${payload.population}.`
        : `No heatmap rows were found for ${payload.population}.`,
    );
    return;
  }
  const z = rows.map((row) => row.values);
  // Keep missing folds missing. A separate black layer supplies their colour and
  // tooltip without replacing them with a measured zero on the fold-change scale.
  const missing = z.map(values => values.map(value =>
    value === null || value === undefined || !Number.isFinite(Number(value)) ? 1 : null));
  const finiteValues = z
    .flat()
    .filter((value) => value !== null && Number.isFinite(Number(value)))
    .map((value) => Number(value));
  const [vmin, vmax] = finiteValues.length ? finiteExtent(finiteValues, -1, 1) : [-1, 1];
  const contrastFactor = 3.0;
  const maxAbs = Math.max(Math.abs(vmin), Math.abs(vmax));
  let colorExtent = maxAbs / contrastFactor;
  if (!(colorExtent > 0)) {
    colorExtent = 1;
  }
  const colorMin = -colorExtent;
  const colorMax = colorExtent;
  const modality = options.modality || differentialFeatureModality();
  const hover = rows.map(row => payload.columns.map(() => featureHover(row.gene, modality)));
  const y = rows.map((row) => row.gene);
  const directions = rows.map((row) => payload.columns.map(() => row.direction));
  const figureHeight = Math.max(560, Math.min(2800, rows.length * 18 + 180));
  const tickStep = Math.max(1, Math.ceil(rows.length / ((figureHeight - 180) / 16)));
  const tickGenes = y.filter((_, i) => i % tickStep === 0);
  plot.classList.remove("hidden");
  if (!detached) document.getElementById("differential-plot-empty").classList.add("hidden");
  Plotly.newPlot(
    plot,
    [
      {
        z: missing,
        text: hover,
        x: payload.columns,
        y,
        type: "heatmap",
        colorscale: [[0, "#000000"], [1, "#000000"]],
        zmin: 0,
        zmax: 1,
        showscale: false,
        hoverongaps: false,
        hovertemplate: "%{text}<br>%{x}<br>log2FC: not retained in the results<extra></extra>",
      },
      {
        z,
        text: hover,
        x: payload.columns,
        y,
        type: "heatmap",
        colorscale: [
          [0.0, "#00f0ff"],
          [0.5, "#000000"],
          [1.0, "#ffff00"],
        ],
        zmin: colorMin,
        zmax: colorMax,
        zmid: 0,
        customdata: directions,
        hoverongaps: false,
        hovertemplate: "%{text}<br>%{x}<br>log2FC=%{z:.3f}<br>%{customdata}<extra></extra>",
        colorbar: {
          title: "log2FC",
          tickmode: "array",
          tickvals: [colorMin, 0, colorMax],
          ticktext: [colorMin.toFixed(2), "0", colorMax.toFixed(2)],
        },
      },
    ],
    {
      title: `Heatmap: ${payload.population}`,
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.94)",
      height: figureHeight,
      margin: { t: 56, l: 170, r: 30, b: 110 },
      xaxis: { tickangle: -40, automargin: true },
      yaxis: { automargin: true, tickfont: { size: 10 }, tickvals: tickGenes, ticktext: tickGenes.map(g => featureDisplayName(g, modality)) },
    },
    { responsive: true }
  );
  plot.on("plotly_click", (event) => {
    const gene = event?.points?.[0]?.y;
    if (gene && !detached) {
      currentDifferentialGene = gene;
      loadDifferentialGeneDetail(gene, payload.population);
    }
  });
}

function renderDifferentialVolcano(payload, geneFilter = null, options = {}) {
  const detached = Boolean(options.targetId);
  if (!detached) destroyDifferentialNetwork();
  const plot = document.getElementById(options.targetId || "differential-plot-area");
  const modality = options.modality || differentialFeatureModality();
  const statisticLabel = payload.statistic_label || "FDR";
  // A comparison with no replicates carries no p-value, so the y axis shows the
  // effect itself. Writing -log10(effect size) there would be a false label.
  const untested = Boolean(payload.untested);
  const yTitle = untested ? statisticLabel : `-log10(${statisticLabel})`;
  const allPoints = payload.points || [];
  const points = geneFilter
    ? allPoints.filter((point) => geneFilter.genes.has(String(point.gene)))
    : allPoints;
  if (!detached) setDifferentialGeneFilterNote(
    describeDifferentialGeneFilter(geneFilter, payload.population, points.length, allPoints.length, "genes"),
  );
  if (!detached) markDifferentialGeneFilterMatched(points.length > 0);
  if (!points.length) {
    if (detached) {plot.textContent = `No points were retained for ${payload.population}.`; return;}
    renderDifferentialEmpty(
      geneFilter
        ? `No volcano point for ${geneFilter.gene} or its interacting genes in ${payload.population}.`
        : (payload.reason
            ? `${payload.reason} No interaction in ${payload.population} carries an effect to plot.`
            : `No volcano data were found for ${payload.population}.`),
    );
    return;
  }
  const up = points.filter((point) => point.direction === "up");
  const down = points.filter((point) => point.direction === "down");
  // A filtered volcano holds few enough points to name every one of them on the plot.
  const pointMode = geneFilter && points.length <= 60 ? "markers+text" : "markers";
  plot.classList.remove("hidden");
  if (!detached) document.getElementById("differential-plot-empty").classList.add("hidden");
  Plotly.newPlot(
    plot,
    [
      {
        x: down.map((point) => point.log2fc),
        y: down.map((point) => point.score),
        text: down.map((point) => featureDisplayName(point.gene, modality)),
        hovertext: down.map(point => featureHover(point.gene, modality)),
        customdata: down.map((point) => [point.gene, point.fdr, point.pval]),
        type: "scattergl",
        mode: pointMode,
        textposition: "top center",
        textfont: { size: 10, color: "#1e293b" },
        name: "Down",
        marker: { color: "#2563eb", size: 16, opacity: 0.72 },
        hovertemplate: `%{hovertext}<br>log2FC=%{x:.3f}<br>${yTitle}=%{y:.3f}<extra></extra>`,
      },
      {
        x: up.map((point) => point.log2fc),
        y: up.map((point) => point.score),
        text: up.map((point) => featureDisplayName(point.gene, modality)),
        hovertext: up.map(point => featureHover(point.gene, modality)),
        customdata: up.map((point) => [point.gene, point.fdr, point.pval]),
        type: "scattergl",
        mode: pointMode,
        textposition: "top center",
        textfont: { size: 10, color: "#1e293b" },
        name: "Up",
        marker: { color: "#dc2626", size: 16, opacity: 0.72 },
        hovertemplate: `%{hovertext}<br>log2FC=%{x:.3f}<br>${yTitle}=%{y:.3f}<extra></extra>`,
      },
    ],
    {
      title: `Volcano: ${payload.population}`,
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.94)",
      margin: { t: 56, l: 60, r: 20, b: 56 },
      height: 640,
      xaxis: { title: "log2 fold change", zeroline: true, zerolinecolor: "rgba(100,116,139,0.45)" },
      yaxis: { title: yTitle },
      hovermode: "closest",
    },
    { responsive: true }
  );
  plot.on("plotly_click", (event) => {
    const gene = event?.points?.[0]?.customdata?.[0];
    if (gene && !detached) {
      currentDifferentialGene = gene;
      loadDifferentialGeneDetail(gene, payload.population);
    }
  });
}

function renderDifferentialGo(payload, geneFilter = null) {
  destroyDifferentialNetwork();
  const plot = document.getElementById("differential-plot-area");
  const allTerms = payload.terms || [];
  // A GO term survives the filter when its own overlapping genes meet the filter set.
  const terms = geneFilter
    ? allTerms.filter((term) => (term.overlap_genes || []).some((gene) => geneFilter.genes.has(String(gene))))
    : allTerms;
  setDifferentialGeneFilterNote(
    describeDifferentialGeneFilter(geneFilter, payload.population, terms.length, allTerms.length, "GO terms"),
  );
  markDifferentialGeneFilterMatched(terms.length > 0);
  if (!terms.length) {
    renderDifferentialEmpty(
      geneFilter
        ? `No GO term for ${geneFilter.gene} or its interacting genes in ${payload.population}.`
        : `No GO term enrichment was available for ${payload.population}.`,
    );
    return;
  }
  const ordered = [...terms].map((term) => {
    const overlapGenes = term.overlap_genes || [];
    // With a filter on, the typed gene names the term wherever the term contains it.
    const filteredPick = geneFilter && overlapGenes.includes(geneFilter.gene) ? geneFilter.gene : null;
    const selectedGene = filteredPick
      || (overlapGenes.includes(currentDifferentialGene)
        ? currentDifferentialGene
        : (term.selected_gene || overlapGenes[0] || null));
    return {
      ...term,
      selected_gene: selectedGene,
      z_score: Number(term.z_score),
      fdr_plot: Number(term.fdr_plot || term.fdr || term.p_value),
      p_value: Number(term.p_value),
      fdr: Number(term.fdr),
    };
  }).filter((term) => Number.isFinite(term.z_score) && Number.isFinite(term.fdr_plot) && term.fdr_plot > 0);
  if (!ordered.length) {
    renderDifferentialEmpty(`No GO term enrichment was available for ${payload.population}.`);
    return;
  }
  const significant = ordered.filter((term) => Boolean(term.is_selected_positive_sig));
  const background = ordered.filter((term) => !term.is_selected_positive_sig);
  plot.classList.remove("hidden");
  document.getElementById("differential-plot-empty").classList.add("hidden");
  Plotly.newPlot(
    plot,
    [
      {
        x: background.map((term) => term.z_score),
        y: background.map((term) => term.fdr_plot),
        type: "scattergl",
        mode: "markers",
        name: "Other terms",
        customdata: background.map((term) => [
          term.selected_gene,
          term.direction,
          (term.overlap_genes || []).join(", "),
          term.overlap_genes || [],
          term.term_name,
          term.z_score,
          term.p_value,
          term.fdr,
        ]),
        marker: {
          color: "#d1d5db",
          size: 11,
          opacity: 0.95,
        },
        hovertemplate: (
          "%{customdata[4]}<br>Z-score=%{x:.3f}<br>FDR=%{y:.3e}<br>Fisher p=%{customdata[6]:.3e}"
          + "<br>Selected gene: %{customdata[0]}"
          + "<br>GO genes: %{customdata[2]}<extra></extra>"
        ),
      },
      {
        x: significant.map((term) => term.z_score),
        y: significant.map((term) => term.fdr_plot),
        type: "scattergl",
        mode: "markers",
        name: "GO-Elite selected terms",
        customdata: significant.map((term) => [
          term.selected_gene,
          term.direction,
          (term.overlap_genes || []).join(", "),
          term.overlap_genes || [],
          term.term_name,
          term.z_score,
          term.p_value,
          term.fdr,
        ]),
        marker: {
          color: "#1f19c7",
          size: 11,
          opacity: 0.98,
        },
        hovertemplate: (
          "%{customdata[4]}<br>Z-score=%{x:.3f}<br>FDR=%{y:.3e}<br>Fisher p=%{customdata[6]:.3e}"
          + "<br>Selected gene: %{customdata[0]}"
          + "<br>GO genes: %{customdata[2]}<extra></extra>"
        ),
      },
    ],
    {
      title: `GO terms: ${payload.population}`,
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.94)",
      margin: { t: 56, l: 86, r: 72, b: 72 },
      height: 720,
      xaxis: {
        title: "Z-Score",
        zeroline: false,
        range: [
          Math.min(-10, Math.floor(Math.min(...ordered.map((term) => term.z_score)) - 0.5)),
          Math.max(20, Math.ceil(Math.max(...ordered.map((term) => term.z_score)) + 2.5)),
        ],
      },
      yaxis: {
        title: "Fishers FDR p",
        type: "log",
        autorange: true,
      },
      showlegend: false,
    },
    { responsive: true }
  );
  plot.on("plotly_click", (event) => {
    const selectedGene = event?.points?.[0]?.customdata?.[0];
    const overlapGenes = event?.points?.[0]?.customdata?.[3] || [];
    let gene = selectedGene;
    if (Array.isArray(overlapGenes) && overlapGenes.length > 1) {
      const response = window.prompt(
        `Select a gene from this GO term:\n${overlapGenes.join(", ")}`,
        selectedGene || overlapGenes[0] || ""
      );
      if (response === null) {
        return;
      }
      const trimmed = response.trim();
      if (trimmed && overlapGenes.includes(trimmed)) {
        gene = trimmed;
      }
    }
    if (gene) {
      currentDifferentialGene = gene;
      loadDifferentialGeneDetail(gene, payload.population);
    }
  });
}

function renderDifferentialNetwork(payload, geneFilter = null) {
  if (payload && payload.network_type === "cell_communication_diff") {
    renderDifferentialCommunicationNetwork(payload, geneFilter);
    return;
  }
  const plot = document.getElementById("differential-plot-area");
  Plotly.purge(plot);
  destroyDifferentialNetwork();
  // With a filter on, keep the typed gene and the nodes it connects to, and keep only
  // the edges whose two ends both survive.
  const allElements = payload.elements || [];
  const keptElements = geneFilter
    ? allElements.filter((element) => {
      const data = element && element.data ? element.data : null;
      if (!data) {
        return false;
      }
      if (data.source && data.target) {
        return geneFilter.genes.has(String(data.source)) && geneFilter.genes.has(String(data.target));
      }
      return data.id ? geneFilter.genes.has(String(data.id)) : false;
    })
    : allElements;
  const elements = keptElements.map((element) => {
    if (!element.data || !element.data.id || element.data.source) {
      return element;
    }
    return {
      data: {
        ...element.data,
        color: networkFoldColor(element.data.log2fc),
      },
    };
  });
  const countNodes = (list) => list.filter((element) => element && element.data
    && element.data.id && !element.data.source).length;
  setDifferentialGeneFilterNote(
    describeDifferentialGeneFilter(
      geneFilter, payload.population, countNodes(keptElements), countNodes(allElements), "nodes"),
  );
  markDifferentialGeneFilterMatched(countNodes(keptElements) > 0);
  if (!elements.length) {
    renderDifferentialEmpty(
      geneFilter
        ? `${geneFilter.gene} has no interaction network node in ${payload.population}.`
        : `No interaction network was available for ${payload.population}.`,
    );
    return;
  }
  plot.classList.remove("hidden");
  document.getElementById("differential-plot-empty").classList.add("hidden");
  differentialCy = cytoscape({
    container: plot,
    elements,
    style: [
      {
        selector: "node",
        style: {
          "background-color": "data(color)",
          label: "data(label)",
          color: "#0f172a",
          "font-size": 12,
          "text-valign": "center",
          "text-halign": "center",
          width: 26,
          height: 26,
        },
      },
      {
        selector: "edge",
        style: {
          // GRN edges carry a score (regulatory activity) -> encode as width so cell-state
          // differences are visible (e.g. HLF edges thick in HSC, absent in monocytes).
          width: (edge) => {
            const s = Math.abs(Number(edge.data("score")) || 0);
            return s > 0 ? Math.max(1, Math.min(9, 1 + s * 24)) : 1.8;
          },
          "line-color": networkEdgeColor,
          "target-arrow-color": networkEdgeColor,
          "target-arrow-shape": networkEdgeArrowShape,
          "curve-style": "bezier",
          opacity: 0.85,
        },
      },
      {
        selector: "node:selected",
        style: {
          "border-width": 3,
          "border-color": "#0f172a",
        },
      },
    ],
    layout: {
      name: "cose",
      animate: true,
      fit: true,
      padding: 36,
      randomize: true,
      idealEdgeLength: 80,
      nodeOverlap: 8,
      componentSpacing: 90,
    },
  });
  differentialCy.on("tap", "node", (event) => {
    const gene = event?.target?.data("id");
    if (gene) {
      currentDifferentialGene = gene;
      loadDifferentialGeneDetail(gene, payload.population);
    }
  });
}

function setDifferentialNetworkHoverTooltip(text, renderedPosition = null) {
  const plot = document.getElementById("differential-plot-area");
  if (!plot) {
    return;
  }
  let tooltip = plot.querySelector(".network-hover-tooltip");
  if (!tooltip) {
    tooltip = document.createElement("div");
    tooltip.className = "network-hover-tooltip";
    plot.appendChild(tooltip);
  }
  const message = String(text || "").trim();
  if (!message) {
    tooltip.classList.add("hidden");
    tooltip.textContent = "";
    return;
  }
  tooltip.textContent = message;
  tooltip.classList.remove("hidden");
  if (renderedPosition) {
    tooltip.style.left = `${Math.min(plot.clientWidth - 260, Math.max(12, renderedPosition.x + 12))}px`;
    tooltip.style.top = `${Math.min(plot.clientHeight - 120, Math.max(12, renderedPosition.y + 12))}px`;
  }
}

function renderDifferentialCommunicationNetwork(payload, geneFilter = null) {
  const plot = document.getElementById("differential-plot-area");
  Plotly.purge(plot);
  destroyDifferentialNetwork();
  const allElements = payload.elements || [];
  // The nodes are cell states, so the filter works on the edges: keep an edge that uses
  // the typed gene as its ligand or its receptor, then keep the states those edges join
  // plus the focus state, so the surviving edges still have both ends.
  let elements = allElements;
  if (geneFilter) {
    const keptEdges = allElements.filter((element) => {
      const data = element && element.data ? element.data : null;
      return Boolean(data && data.source && data.target)
        && communicationEdgeFeatures(data).some((value) => geneFilter.genes.has(value));
    });
    const keepNodes = new Set();
    keptEdges.forEach((edge) => {
      keepNodes.add(String(edge.data.source));
      keepNodes.add(String(edge.data.target));
    });
    allElements.forEach((element) => {
      const data = element && element.data ? element.data : null;
      if (data && !data.source && data.node_type === "focus" && data.id) {
        keepNodes.add(String(data.id));
      }
    });
    elements = allElements.filter((element) => {
      const data = element && element.data ? element.data : null;
      if (!data) return false;
      if (data.source && data.target) return keptEdges.indexOf(element) >= 0;
      return data.id ? keepNodes.has(String(data.id)) : false;
    });
    const totalEdges = allElements.filter((e) => e && e.data && e.data.source).length;
    setDifferentialGeneFilterNote(describeCommunicationGeneFilter(
      geneFilter, payload.population, keptEdges.length, totalEdges, "interactions"));
    markDifferentialGeneFilterMatched(keptEdges.length > 0);
    // No edge survived. The focus state alone is not a network, so say so instead of
    // drawing one lonely node.
    if (!keptEdges.length) {
      elements = [];
    }
  } else {
    setDifferentialGeneFilterNote("");
    markDifferentialGeneFilterMatched(true);
  }
  if (!elements.length) {
    renderDifferentialEmpty(
      geneFilter
        ? `No cell communication interaction uses ${geneFilter.gene} in ${payload.population}.`
        : `No differential cell-state network was available for ${payload.population}.`,
    );
    return;
  }
  const usePresetLayout = elements.some((element) => element && !element.data?.source && element.position);
  plot.classList.remove("hidden");
  document.getElementById("differential-plot-empty").classList.add("hidden");
  differentialCy = cytoscape({
    container: plot,
    elements,
    style: [
      {
        selector: "node",
        style: {
          "background-color": "data(color)",
          label: "data(label)",
          color: "#0f172a",
          "font-size": 12,
          "text-valign": "center",
          "text-halign": "center",
          width: 34,
          height: 34,
          "border-width": 1,
          "border-color": "#94a3b8",
        },
      },
      {
        selector: "node[node_type = 'focus']",
        style: {
          width: 54,
          height: 54,
          color: "#ffffff",
          "font-weight": 700,
          "border-width": 3,
          "border-color": "#134e4a",
        },
      },
      {
        selector: "edge",
        style: {
          width: "data(weight)",
          "line-color": "data(edge_color)",
          "target-arrow-color": "data(edge_color)",
          "target-arrow-shape": "triangle",
          "curve-style": "bezier",
          opacity: "data(edge_opacity)",
        },
      },
      {
        selector: "edge.hovered",
        style: {
          opacity: 1,
          label: "data(label)",
          color: "#0f172a",
          "font-size": 10,
          "text-background-color": "#ffffff",
          "text-background-opacity": 0.88,
          "text-background-padding": 3,
        },
      },
      {
        selector: "node:selected",
        style: {
          "border-width": 4,
          "border-color": "#f97316",
        },
      },
    ],
    layout: usePresetLayout
      ? {
        name: "preset",
        fit: true,
        padding: 56,
      }
      : {
        name: "circle",
        animate: true,
        fit: true,
        padding: 56,
      },
  });
  differentialCy.on("mouseover", "edge", (event) => {
    event.target.addClass("hovered");
    setDifferentialNetworkHoverTooltip(event.target.data("tooltip"), event.renderedPosition);
  });
  differentialCy.on("mouseout", "edge", (event) => {
    event.target.removeClass("hovered");
    setDifferentialNetworkHoverTooltip("");
  });
  differentialCy.on("tap", "edge", (event) => {
    const gene = event?.target?.data("gene");
    event.target.addClass("hovered");
    setDifferentialNetworkHoverTooltip(event.target.data("tooltip"), event.renderedPosition);
    if (!gene) {
      return;
    }
    currentDifferentialGene = gene;
    const topInteractions = event.target.data("top_interactions") || [];
    const top = topInteractions.find((entry) => String(entry.gene || "") === String(gene)) || topInteractions[0] || {};
    const ligand = String(top.ligand || "").trim();
    const receptor = String(top.receptor || "").trim();
    const role = currentDifferentialFeatureRole === "receptor" && receptor ? "receptor" : "ligand";
    const featureSymbol = role === "ligand" ? (ligand || receptor) : (receptor || ligand);
    currentDifferentialFeatureRole = role;
    loadDifferentialGeneDetail(gene, payload.population, featureSymbol ? { feature: featureSymbol } : undefined);
  });
}

function renderDifferentialCommunicationTable(payload, geneFilter = null) {
  destroyDifferentialNetwork();
  const plot = document.getElementById("differential-plot-area");
  const allRows = payload.rows || [];
  // One row is one ligand-receptor interaction, so the filter keeps a row whose ligand
  // or whose receptor is the typed gene.
  const rows = geneFilter
    ? allRows.filter((row) => communicationRowMatches(row, geneFilter))
    : allRows;
  const columns = payload.columns || [];
  setDifferentialGeneFilterNote(describeCommunicationGeneFilter(
    geneFilter, payload.population, rows.length, allRows.length, "interactions"));
  markDifferentialGeneFilterMatched(rows.length > 0);
  if (!rows.length || !columns.length) {
    renderDifferentialEmpty(
      geneFilter && allRows.length
        ? `No cell communication interaction uses ${geneFilter.gene} in ${payload.population}.`
        : `No differential interaction table was available for ${payload.population}.`,
    );
    return;
  }
  const labels = columns.map((column) => column
    .replace("delta_score", "delta score")
    .replace("case_mean_score", "case mean")
    .replace("control_mean_score", "control mean")
    .replace("lr_expression_score", "LR expression")
    .replace("receiver_response_score", "response")
    .replaceAll("_", " "));
  const values = columns.map((column) => rows.map((row) => {
    const value = row[column];
    return Number.isFinite(Number(value)) && String(value).trim() !== "" ? Number(value).toFixed(3) : String(value ?? "");
  }));
  plot.classList.remove("hidden");
  document.getElementById("differential-plot-empty").classList.add("hidden");
  Plotly.newPlot(plot, [{
    type: "table",
    header: {
      values: labels,
      align: "left",
      fill: { color: "#0f766e" },
      font: { color: "white", size: 11 },
    },
    cells: {
      values,
      align: "left",
      fill: { color: rows.map((_, index) => (index % 2 ? "#f8fafc" : "#ffffff")) },
      font: { color: "#0f172a", size: 10 },
      height: 24,
    },
  }], {
    title: `Top differential cell-communication interactions for ${payload.population}`,
    paper_bgcolor: "rgba(0,0,0,0)",
    height: Math.max(520, Math.min(920, rows.length * 26 + 110)),
    margin: { t: 46, l: 12, r: 12, b: 12 },
  }, { responsive: true });
  plot.on("plotly_click", (event) => {
    const pointNumber = event?.points?.[0]?.pointNumber;
    const rowIndex = Array.isArray(pointNumber) ? Number(pointNumber[0]) : Number(pointNumber);
    const row = Number.isInteger(rowIndex) ? rows[rowIndex] : null;
    const gene = row && row.gene ? String(row.gene) : "";
    if (!gene) {
      return;
    }
    currentDifferentialGene = gene;
    const ligand = row && row.ligand ? String(row.ligand) : "";
    const receptor = row && row.receptor ? String(row.receptor) : "";
    const role = currentDifferentialFeatureRole === "receptor" && receptor ? "receptor" : "ligand";
    const featureSymbol = role === "ligand" ? (ligand || receptor) : (receptor || ligand);
    currentDifferentialFeatureRole = role;
    loadDifferentialGeneDetail(gene, payload.population, featureSymbol ? { feature: featureSymbol } : undefined);
  });
}

async function loadDifferentialGeneDetail(gene, population, options) {
  const request = ++differentialDetailRequest;
  const runId = currentDifferentialState?.run_id;
  const jobId = document.getElementById("results-job-id").value.trim();
  const generation = explorePayloadCache.generation;
  const isCurrent = () => request === differentialDetailRequest &&
    generation === explorePayloadCache.generation &&
    runId === currentDifferentialState?.run_id &&
    jobId === document.getElementById("results-job-id").value.trim();
  if (!gene || !population || !jobId) {
    resetDifferentialGeneDetail();
    return;
  }
  const opts = options || {};
  let url = apiPath(`/jobs/${jobId}/differential/interactive/gene?population=${encodeURIComponent(population)}&gene=${encodeURIComponent(gene)}`);
  if (opts.feature) {
    url += `&feature=${encodeURIComponent(opts.feature)}`;
  }
  try {
    const payload = await fetchDifferentialJson(url);
    if (!isCurrent()) return;
    currentDifferentialPopulation = payload.population || population;
    if (payload.interaction_key || payload.ligand || payload.receptor) {
      currentDifferentialInteraction = {
        population: payload.population || population,
        interaction_key: payload.interaction_key || gene,
        interaction: payload.interaction || payload.gene,
        ligand: payload.ligand || "",
        receptor: payload.receptor || "",
        sender_state: payload.sender_state || "",
        receiver_state: payload.receiver_state || payload.population || population,
      };
      if (payload.feature_role === "ligand" || payload.feature_role === "receptor") {
        currentDifferentialFeatureRole = payload.feature_role;
      }
    } else {
      currentDifferentialInteraction = null;
    }
    renderDifferentialGeneDetail(payload);
  } catch (err) {
    if (!isCurrent()) return;
    resetDifferentialGeneDetail();
    document.getElementById("differential-selected-gene").textContent = gene;
    document.getElementById("differential-gene-empty").textContent = err.message || "Unable to load gene detail.";
    document.getElementById("differential-gene-empty").classList.remove("hidden");
  }
}

function renderDifferentialGeneDetail(payload) {
  const modality = differentialFeatureModality();
  const displayGene = featureDisplayName(payload.gene, modality);
  const plot = document.getElementById("differential-gene-plot");
  const empty = document.getElementById("differential-gene-empty");
  const stats = document.getElementById("differential-gene-stats");
  const downloadButton = document.getElementById("download-differential-gene-btn");
  const isCommunication = isCurrentDifferentialCommunicationAnalysis(payload);
  const isFeatureExpression = payload.view_kind === "feature_expression";
  const yTitle = payload.value_label || (isFeatureExpression
    ? "Normalized expression"
    : (isCommunication ? "fastComm communication score" : "Normalized expression"));
  const headerLabel = isFeatureExpression
    ? `${displayGene} (${payload.feature_role || "feature"}) in ${payload.feature_state || payload.population}`
    : `${displayGene} in ${payload.population}`;
  document.getElementById("differential-selected-gene").textContent = headerLabel;
  updateDifferentialLrToggle(payload);
  plot.classList.remove("hidden");
  empty.classList.add("hidden");
  downloadButton.href = "#";
  downloadButton.classList.remove("hidden");

  const traces = (payload.groups || []).map((group, index) => ({
    type: "violin",
    name: group.label,
    y: group.values,
    points: "all",
    pointpos: 0,
    jitter: 0.28,
    marker: {
      size: 2,
      opacity: 0.35,
      color: index === 0 ? "#dc2626" : "#2563eb",
    },
    line: {
      color: index === 0 ? "#dc2626" : "#2563eb",
    },
    box: { visible: true },
    meanline: { visible: true },
    hovertemplate: `${featureHover(payload.gene, modality)}<br>${group.label}<br>${isFeatureExpression ? "expr" : (isCommunication ? "score" : "expr")}=%{y:.3f}<extra></extra>`,
  }));
  const titleSubject = isFeatureExpression
    ? `${displayGene} in ${payload.feature_state || payload.population}`
    : displayGene;
  Plotly.newPlot(
    plot,
    traces,
    {
      // The y axis already names the measure, so the title carries only the subject.
      // Nathan, 2026-09-01: "Just make it the gene name. The prefix is unnecessary."
      title: {text: featureAnnotation(payload.gene, modality) ? featurePlotTitle(payload.gene, modality) : titleSubject, font:{size:14}},
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.94)",
      margin: { t: featureAnnotation(payload.gene, modality) ? 90 : 52, l: 50, r: 18, b: 48 },
      height: 420,
      yaxis: { title: yTitle },
      xaxis: { automargin: true },
      showlegend: false,
    },
    { responsive: true }
  );
  stats.classList.remove("hidden");
  const pValue = formatDifferentialStat(payload.stats?.p_value);
  const fdr = formatDifferentialStat(payload.stats?.fdr);
  const log2fc = formatDifferentialStat(payload.stats?.log2fc);
  stats.innerHTML = `
    <div class="gene-stat-grid">
      <div class="gene-stat">
        <div class="gene-stat-label">p-value</div>
        <div class="gene-stat-value">${pValue}</div>
      </div>
      <div class="gene-stat">
        <div class="gene-stat-label">FDR</div>
        <div class="gene-stat-value">${fdr}</div>
      </div>
      <div class="gene-stat">
        <div class="gene-stat-label">log2FC</div>
        <div class="gene-stat-value">${log2fc}</div>
      </div>
    </div>
  `;
}

function hideDifferentialLrToggle() {
  const toggle = document.getElementById("differential-lr-toggle");
  if (!toggle) {
    return;
  }
  toggle.classList.add("hidden");
  toggle.hidden = true;
  toggle.setAttribute("aria-hidden", "true");
  toggle.querySelectorAll(".lr-toggle-btn").forEach((btn) => {
    btn.classList.add("hidden");
    btn.disabled = true;
    btn.classList.remove("active");
    btn.textContent = btn.getAttribute("data-lr-role") === "receptor" ? "Receptor" : "Ligand";
  });
  currentDifferentialInteraction = null;
}

function isCurrentDifferentialCommunicationAnalysis(payload) {
  const payloadModality = normalizeModalityId(payload && payload.modality, "");
  const configuredModality = normalizeModalityId(
    (currentDifferentialState && currentDifferentialState.config && currentDifferentialState.config.modality)
      || document.getElementById("differential-modality")?.value
      || "",
    ""
  );
  return payloadModality === "cell_communication" && configuredModality === "cell_communication";
}

function updateDifferentialLrToggle(payload) {
  const toggle = document.getElementById("differential-lr-toggle");
  if (!toggle) {
    return;
  }
  if (!isCurrentDifferentialCommunicationAnalysis(payload)) {
    hideDifferentialLrToggle();
    return;
  }
  const ligand = String((payload && payload.ligand) || "").trim();
  const receptor = String((payload && payload.receptor) || "").trim();
  if (!ligand && !receptor) {
    hideDifferentialLrToggle();
    return;
  }
  toggle.hidden = false;
  toggle.removeAttribute("aria-hidden");
  toggle.classList.remove("hidden");
  const buttons = toggle.querySelectorAll(".lr-toggle-btn");
  const activeRole = payload && payload.feature_role
    ? payload.feature_role
    : currentDifferentialFeatureRole;
  buttons.forEach((btn) => {
    const role = btn.getAttribute("data-lr-role");
    const symbol = role === "ligand" ? ligand : receptor;
    if (!symbol) {
      btn.classList.add("hidden");
      btn.disabled = true;
      btn.textContent = role === "ligand" ? "Ligand" : "Receptor";
    } else {
      btn.classList.remove("hidden");
      btn.disabled = false;
      btn.textContent = `${role === "ligand" ? "Ligand" : "Receptor"}: ${symbol}`;
    }
    btn.classList.toggle("active", role === activeRole);
  });
}

function attachDifferentialLrToggleHandlers() {
  const toggle = document.getElementById("differential-lr-toggle");
  if (!toggle || toggle.dataset.bound === "true") {
    return;
  }
  toggle.dataset.bound = "true";
  toggle.addEventListener("click", (event) => {
    const btn = event.target.closest(".lr-toggle-btn");
    if (!btn || btn.disabled) {
      return;
    }
    const role = btn.getAttribute("data-lr-role");
    if (!role || !currentDifferentialInteraction) {
      return;
    }
    const ctx = currentDifferentialInteraction;
    const featureSymbol = role === "ligand" ? ctx.ligand : ctx.receptor;
    if (!featureSymbol) {
      return;
    }
    currentDifferentialFeatureRole = role;
    loadDifferentialGeneDetail(ctx.interaction_key, ctx.population, { feature: featureSymbol });
  });
}

function formatDifferentialStat(value) {
  if (value === null || value === undefined || Number.isNaN(Number(value))) {
    return "NA";
  }
  const numeric = Number(value);
  if (Math.abs(numeric) > 0 && Math.abs(numeric) < 1e-3) {
    return numeric.toExponential(2);
  }
  return numeric.toFixed(3);
}

function updateDifferentialDownloadButton() {
  const state = currentDifferentialState;
  const button = document.getElementById("download-differential-left-btn");
  if (!state || state.status !== "completed") {
    button.classList.add("hidden");
    button.href = "#";
    return;
  }
  const mode = document.getElementById("differential-viz-mode").value;

  const population = document.getElementById("differential-result-population").value;
  if (!population && mode !== "summary") {
    button.classList.add("hidden");
    button.href = "#";
    return;
  }
  button.href = "#";
  button.classList.remove("hidden");
}

function destroyDifferentialNetwork() {
  if (differentialCy) {
    differentialCy.destroy();
    differentialCy = null;
  }
  setDifferentialNetworkHoverTooltip("");
}

function renderDifferentialEmpty(message) {
  destroyDifferentialNetwork();
  const plot = document.getElementById("differential-plot-area");
  plot._integratedDispose?.();
  Plotly.purge(plot);
  plot.classList.add("hidden");
  const empty = document.getElementById("differential-plot-empty");
  empty.textContent = message;
  empty.classList.remove("hidden");
}

function resetDifferentialResults() {
  ++differentialVisualizationRequest;
  destroyDifferentialNetwork();
  const vizModes = ((currentDifferentialState && currentDifferentialState.visualization_modes) || []).map((entry) => entry.label);
  const vizSummary = vizModes.length ? vizModes.join(", ") : "Heatmap, Volcano, Network, or GO terms";
  const plot = document.getElementById("differential-plot-area");
  plot._integratedDispose?.();
  Plotly.purge(plot);
  plot.classList.add("hidden");
  const empty = document.getElementById("differential-plot-empty");
  empty.textContent = `Run cellHarmony-differential to explore ${vizSummary}.`;
  empty.classList.remove("hidden");
  document.getElementById("download-differential-left-btn").classList.add("hidden");
  const populationSelect = document.getElementById("differential-result-population");
  populationSelect.innerHTML = "";
  currentDifferentialPopulation = "";
  currentDifferentialGene = "";
  // A new differential run invalidates the gene filter and every cached adjacency.
  clearDifferentialGeneFilter();
  syncDifferentialGeneFilterLabel();
  resetDifferentialGeneDetail();
}

function resetDifferentialGeneDetail() {
  ++differentialDetailRequest;
  const featureLabel = String((currentDifferentialState && currentDifferentialState.feature_label) || "gene");
  const isGrn = featureLabel === "TF";   // GRN is the only TF-feature modality
  const detailNoun = isGrn ? "edge" : featureLabel;
  const capitalizedFeature = detailNoun.charAt(0).toUpperCase() + detailNoun.slice(1);
  const plot = document.getElementById("differential-gene-plot");
  Plotly.purge(plot);
  plot.classList.add("hidden");
  document.getElementById("differential-selected-gene").textContent = `Select a ${detailNoun} from the left panel.`;
  document.getElementById("download-differential-gene-btn").classList.add("hidden");
  document.getElementById("download-differential-gene-btn").removeAttribute("href");
  const empty = document.getElementById("differential-gene-empty");
  empty.textContent = `Select a ${detailNoun} from the differential view to compare ${detailNoun} values between groups.`;
  empty.classList.remove("hidden");
  document.getElementById("differential-gene-stats").classList.add("hidden");
  const detailTitle = document.getElementById("differential-detail-title");
  if (detailTitle) {
    detailTitle.textContent = isGrn ? "GRN Detail" : `${capitalizedFeature} Detail`;
  }
  hideDifferentialLrToggle();
}

function clearGeneSuggestions() {
  VISUALIZATION_PANELS.forEach((panelKey) => {
    const datalist = document.getElementById(`${panelKey}-feature-suggestions`);
    if (datalist) {
      datalist.innerHTML = "";
      delete datalist.dataset.catalogKey;
    }
  });
  loadedGeneSuggestionsSignature = "";
}

function clearDisplayFilters() {
  currentDisplayFiltersMeta = null;
  loadedDisplayFiltersJobId = null;
  exploreWarmupJobId = null;
  exploreWarmupPromise = null;
  VISUALIZATION_PANELS.forEach((panelKey) => {
    const filter1Field = document.getElementById(panelElementId(panelKey, "filter1-field"));
    const filter2Field = document.getElementById(panelElementId(panelKey, "filter2-field"));
    const filter1Values = document.getElementById(panelElementId(panelKey, "filter1-values"));
    const filter2Values = document.getElementById(panelElementId(panelKey, "filter2-values"));
    const secondaryRow = document.getElementById(panelElementId(panelKey, "filter-secondary-row"));
    if (filter1Field) {
      filter1Field.innerHTML = "";
    }
    if (filter2Field) {
      filter2Field.innerHTML = "";
    }
    if (filter1Values) {
      filter1Values.innerHTML = "";
    }
    if (filter2Values) {
      filter2Values.innerHTML = "";
    }
    if (secondaryRow) {
      secondaryRow.classList.remove("hidden");
    }
  });
}

async function loadGeneSuggestions(jobId) {
  const generation = explorePayloadCache.generation;
  const signature = [
    generation,
    String(jobId || "").trim(),
    ...VISUALIZATION_PANELS.map((panelKey) => `${panelKey}:${panelModality(panelKey)}`),
  ].join("|");
  if (!jobId || loadedGeneSuggestionsSignature === signature) {
    return;
  }
  try {
    const panels = VISUALIZATION_PANELS.map(panelKey => ({panelKey, modality: panelModality(panelKey)}));
    const catalogs = new Map();
    await Promise.all([ensureFeatureAnnotations(jobId), ...[...new Set(panels.map(p => p.modality))].map(async modality => {
      catalogs.set(modality, await exploreMetadataCache.fetch(apiPath(`/jobs/${jobId}/genes?modality=${encodeURIComponent(modality)}`)));
    })]);
    if (generation !== explorePayloadCache.generation || jobId !== getResultsJobId()) return;
    for (const {panelKey, modality} of panels) {
      if (modality !== panelModality(panelKey)) continue;
      const datalist = document.getElementById(`${panelKey}-feature-suggestions`);
      if (!datalist) {
        continue;
      }
      const catalogKey = `${generation}|${jobId}|${modality}`;
      if (datalist.dataset.catalogKey === catalogKey) continue;
      const data = catalogs.get(modality);
      const fragment = document.createDocumentFragment();
      const seen = new Set();
      // `accepted` is what may stay in the box; `seen` is what the box offers.
      const accepted = new Set();
      const features = [];
      (data.genes || []).forEach((gene) => {
        const value = String(gene || "").trim();
        if (!value || seen.has(value)) {
          return;
        }
        seen.add(value);
        accepted.add(value);
        features.push(value);
        const option = document.createElement("option");
        option.value = value;
        option.label = featureDisplayName(value, modality);
        fragment.appendChild(option);
      });
      datalist.replaceChildren(fragment);
      datalist.dataset.catalogKey = catalogKey;
      // A NAME THE SERVER CAN RESOLVE IS NEVER OVERWRITTEN.
      //
      // Nathan, 2026-09-08: "every name I select defaults to CE(18:2)". The reset below
      // fires whenever the typed value is not in the suggestion list, and it replaces it
      // with the FIRST suggestion. Once lipids began showing "18:2 Cholesterol ester",
      // the list and the value could legitimately disagree: a bundle resolves both the
      // display name and the abbreviation, so `CE(20:3)` is valid and was being wiped
      // because only display names are offered.
      //
      // So the accepted set is the suggestions PLUS the keys the payload names, while the
      // datalist still shows only the reader's name. A payload without `keys` -- every
      // modality that has no display column -- leaves this exactly as it was.
      (data.keys || []).forEach((key) => {
        const value = String(key || "").trim();
        if (value) accepted.add(value);
      });
      const input = document.getElementById(panelElementId(panelKey, "gene-query"));
      if (input) {
        input.setAttribute("list", `${panelKey}-feature-suggestions`);
        const currentValue = String(input.value || "").trim();
        if (!currentValue || !accepted.has(currentValue)) {
          input.value = preferredFeatureForModality(modality, features);
        }
      }
      updatePanelFeatureInput(panelKey);
    }
    loadedGeneSuggestionsSignature = signature;
  } catch (err) {
    console.warn(err);
  }
}

function populateSelectOptions(selectEl, options, selectedValue, includeBlank = false) {
  selectEl.innerHTML = "";
  if (includeBlank) {
    const blank = document.createElement("option");
    blank.value = "";
    blank.textContent = "None";
    selectEl.appendChild(blank);
  }
  (options || []).forEach((optionData) => {
    const option = document.createElement("option");
    option.value = optionData.value;
    option.textContent = optionData.label;
    if (selectedValue && optionData.value === selectedValue) {
      option.selected = true;
    }
    selectEl.appendChild(option);
  });
}

function syncDisplayFilterValueOptions(panelKey, index) {
  const fieldSelect = document.getElementById(panelElementId(panelKey, `filter${index}-field`));
  const valueSelect = document.getElementById(panelElementId(panelKey, `filter${index}-values`));
  const field = fieldSelect.value;
  valueSelect.innerHTML = "";
  const values = (currentDisplayFiltersMeta?.values && currentDisplayFiltersMeta.values[field]) || [];
  const allOption = document.createElement("option");
  allOption.value = "";
  allOption.textContent = "All";
  valueSelect.appendChild(allOption);
  values.forEach((value) => {
    const option = document.createElement("option");
    option.value = value;
    option.textContent = value;
    valueSelect.appendChild(option);
  });
  valueSelect.value = "";
  valueSelect.disabled = !field;
}

function populateDisplayFilterControlsForPanel(panelKey, meta) {
  const fields = (meta && meta.fields) || [];
  const primaryField = (meta && meta.default_primary_field) || "";
  const secondaryField = (meta && meta.default_secondary_field) || "";
  const showSecondary = !meta || meta.show_secondary !== false;
  populateSelectOptions(document.getElementById(panelElementId(panelKey, "filter1-field")), fields, primaryField, false);
  populateSelectOptions(document.getElementById(panelElementId(panelKey, "filter2-field")), fields, secondaryField, true);
  syncDisplayFilterValueOptions(panelKey, 1);
  syncDisplayFilterValueOptions(panelKey, 2);
  document.getElementById(panelElementId(panelKey, "filter-secondary-row")).classList.toggle("hidden", !showSecondary);
  if (!showSecondary) {
    document.getElementById(panelElementId(panelKey, "filter2-field")).value = "";
    document.getElementById(panelElementId(panelKey, "filter2-values")).innerHTML = "";
    document.getElementById(panelElementId(panelKey, "filter2-values")).disabled = true;
  }
}

function populateDisplayFilterControls(meta) {
  currentDisplayFiltersMeta = meta || null;
  VISUALIZATION_PANELS.forEach((panelKey) => {
    populateDisplayFilterControlsForPanel(panelKey, meta);
  });
  updateExpressionModeOptions();
}

async function loadDisplayFilters(jobId) {
  if (!jobId || loadedDisplayFiltersJobId === jobId) {
    return;
  }
  try {
    const generation = explorePayloadCache.generation;
    const data = await exploreMetadataCache.fetch(apiPath(`/jobs/${jobId}/display-filters`));
    if (generation !== explorePayloadCache.generation || jobId !== getResultsJobId()) return;
    populateDisplayFilterControls(data);
    loadedDisplayFiltersJobId = jobId;
  } catch (err) {
    console.warn(err);
  }
}

async function warmExploreResults(jobId) {
  const generation = explorePayloadCache.generation;
  const isCurrent = () => generation === explorePayloadCache.generation && jobId === getResultsJobId();
  if (!jobId) {
    return;
  }
  if (exploreWarmupPromise && exploreWarmupJobId === jobId) {
    return exploreWarmupPromise;
  }
  const warmupPromise = (async () => {
    await loadDisplayFilters(jobId);
    if (!isCurrent()) return;
    if (loadedResultsJobId !== jobId) {
      loadedResultsJobId = jobId;
    }
    await refreshResults();
  })();
  exploreWarmupJobId = jobId;
  const ownedPromise = warmupPromise.finally(() => {
    if (exploreWarmupPromise === ownedPromise) {
      exploreWarmupJobId = null;
      exploreWarmupPromise = null;
    }
  });
  exploreWarmupPromise = ownedPromise;
  return exploreWarmupPromise;
}

function getDisplayFilterParams(panelKey) {
  const params = new URLSearchParams();
  const appendFilter = (index) => {
    const field = document.getElementById(panelElementId(panelKey, `filter${index}-field`)).value;
    const value = document.getElementById(panelElementId(panelKey, `filter${index}-values`)).value;
    if (!field || !value) {
      return;
    }
    params.append(`filter${index}_field`, field);
    params.append(`filter${index}_values`, value);
  };
  appendFilter(1);
  appendFilter(2);
  return params;
}

function getDisplayFilterSummary(panelKey) {
  const parts = [];
  const appendFilter = (index) => {
    const fieldSelect = document.getElementById(panelElementId(panelKey, `filter${index}-field`));
    const valueSelect = document.getElementById(panelElementId(panelKey, `filter${index}-values`));
    if (!fieldSelect || !valueSelect) {
      return;
    }
    const field = fieldSelect.value;
    const value = valueSelect.value;
    if (!field || !value) {
      return;
    }
    parts.push(`${field}: ${value}`);
  };
  appendFilter(1);
  appendFilter(2);
  return parts.join(" | ");
}

function updateBaselineFilterSummaries(panelKey) {
  const summary = getDisplayFilterSummary(panelKey);
  const text = summary ? `Display only: ${summary}` : "";
  setPanelSummary(panelKey, text);
}

function getPlotDotScale() {
  const value = Number(document.getElementById("plot-dot-scale")?.value || "0.5");
  return Number.isFinite(value) && value > 0 ? value * 4 : 1;
}

function setResultMode(mode) {
  const baseline = document.getElementById("baseline-results-view");
  const differential = document.getElementById("differential-results-view");
  if (currentJobStatus !== "completed" || !areExploreResultsReady()) {
    baseline.classList.add("hidden");
    differential.classList.add("hidden");
    setResultsControlsDisabled(true);
    return;
  }
  baseline.classList.remove("hidden");
  differential.classList.toggle("hidden", mode !== "differential");
  setResultsControlsDisabled(false);
}

function setResultsControlsDisabled(disabled) {
  VISUALIZATION_PANELS.forEach((panelKey) => {
    const controls = [
      document.getElementById(panelElementId(panelKey, "mode")),
      document.getElementById(panelElementId(panelKey, "modality")),
      document.getElementById(panelElementId(panelKey, "gene-query")),
      document.getElementById(panelElementId(panelKey, "marker-population")),
      document.getElementById(panelElementId(panelKey, "filter1-field")),
      document.getElementById(panelElementId(panelKey, "filter1-values")),
      document.getElementById(panelElementId(panelKey, "filter2-field")),
      document.getElementById(panelElementId(panelKey, "filter2-values")),
    ];
    controls.forEach((control) => {
      if (!control) {
        return;
      }
      control.disabled = disabled;
    });
  });
}

function isUmapMode(mode) {
  return mode === "relative" || mode === "cluster" || mode === "frequency";
}

function requiresGeneMode(mode) {
  return mode === "expression_umap" || mode === "violin";
}

function panelModeLabel(mode) {
  const labels = {
    relative: "umap_broad",
    cluster: "umap_cell_types",
    frequency: "cell_frequency",
    expression_umap: "expression_umap",
    violin: "violin",
    marker_heatmap: "marker_heatmap",
    marker_network: "marker_network",
    fastcomm_network: "fastcomm_network",
    grn_network: "grn_network",
  };
  return labels[mode] || "plot";
}

// Column transport removes repeated keys and labels without removing any cells.
function expandPlotColumns(payload) {
  payload = {...payload}; // Cached encoded columns remain untouched by expansion.
  for (const name of ["query", "reference", "umap", "scatter"]) {
    const table = payload?.[name];
    if (table?.encoding !== "columns-v1") continue;
    const fields = Object.keys(table.columns);
    payload[name] = Array.from({length: table.length}, (_, i) => {
      const row = {};
      for (const field of fields) {
        const value = table.columns[field][i];
        row[field] = table.dictionaries[field] ? table.dictionaries[field][value] : value;
      }
      return row;
    });
  }
  return payload;
}

async function loadVisualizationPanel(panelKey) {
  const jobId = document.getElementById("results-job-id").value.trim();
  const mode = getPanelSelectValue(panelKey, "mode");
  const modality = panelModality(panelKey);
  const requestId = ++panelVisualizationRequest[panelKey];
  const generation = explorePayloadCache.generation;
  const isCurrent = () => requestId === panelVisualizationRequest[panelKey]
    && generation === explorePayloadCache.generation
    && jobId === document.getElementById("results-job-id").value.trim()
    && mode === getPanelSelectValue(panelKey, "mode");
  if (!jobId || !mode) {
    return;
  }

  if(mode.startsWith("integrated_")) {
    resetVisualizationSurface(panelKey);
    // Reset can park a cached SVG and replace the panel's plot element.
    // Resolve the host afterward so integrated markup cannot overwrite it.
    const host=document.getElementById(panelElementId(panelKey,"plot"));
    setPanelSummary(panelKey, "");
    host.classList.remove("hidden");
    await ScalableIntegrated.mount(host,integratedOptions(jobId,mode,getPanelSelectValue(panelKey,"marker-population"),modality,"marker"));
    return;
  }

  if (mode === "goelite_biomarkers") {
    const state = getPanelSelectValue(panelKey,"marker-population") || currentBiomarkerStates[0];
    try {
      const payload = await explorePayloadCache.fetch(apiPath(`/jobs/${jobId}/biomarkers/goelite?state=${encodeURIComponent(state)}`));
      if (!isCurrent()) return;
      panelPlotData[panelKey] = {source:mode,payload};
    } catch (error) {
      if (!isCurrent()) return;
      panelPlotData[panelKey] = {source:"error",payload:{message:error.message}};
    }
    renderVisualizationPanel(panelKey); return;
  }

  if (mode === "cluster_associations") {
    const params = new URLSearchParams();
    params.set("x_by", getPanelSelectValue(panelKey, "association-x") || "unsupervised_cluster");
    appendGeneSetSubsetParams(params, panelKey);
    try {
      const payload = await explorePayloadCache.fetch(apiPath(`/jobs/${jobId}/cluster-associations?${params}`));
      if (!isCurrent()) return;
      panelPlotData[panelKey] = {source:mode, payload};
    } catch (error) {
      if (!isCurrent()) return;
      panelPlotData[panelKey] = {source:"error", payload:{message:error.message}};
    }
    renderVisualizationPanel(panelKey);
    return;
  }

  // Gene-set plot types fetch their own payload and draw it here, so they do not
  // travel through the single-molecule expression path below.
  if (GENE_SET_MODES.has(mode)) {
    // Use initialized grouping controls for the first request as well as later
    // ones. Otherwise the first URL omits group_by and misses the reuse cache.
    await refreshGroupControls(panelKey);
    if (!isCurrent()) return;
    const genes = panelGeneSet(panelKey);
    const params = new URLSearchParams();
    // The DotPlot and CombPlot read the same modality the panel is set to. Without
    // this they always read RNA, so choosing ADT or Lipids left them unchanged.
    params.set("modality", modality);
    if (genes.length) {
      params.set("genes", genes.join(","));
    }
    if (mode === "combplot") {
      params.set("deferred", "true");
      params.set("unit", panelCombUnit(panelKey));
      params.set("cells_per_sample", String(panelCellsPerSample(panelKey)));
      if (panelCombUnit(panelKey) === "donor") params.set("min_cells", String(panelCombMinCells(panelKey)));
    }
    // "Filter data to display" restricts these plots too, not only the UMAP and
    // violin. Without this the DotPlot and CombPlot ignored both annotation rows.
    appendGeneSetSubsetParams(params, panelKey);
    // Group by, and which levels to show. This call was lost in an edit, so
    // `group_by` stopped being sent and the plot silently stayed on cell state
    // however the control was set.
    appendGeneSetGroupParams(params, panelKey);
    const query = params.toString() ? `?${params.toString()}` : "";
    if (mode === "combplot") setPanelSummary(panelKey, "Preparing CombPlot…");
    try {
      const payload = await explorePayloadCache.fetch(apiPath(`/api/jobs/${jobId}/${mode}${query}`),
        message => {if (isCurrent()) setPanelSummary(panelKey, message);});
      if (!isCurrent()) return;
      panelPlotData[panelKey] = { source: mode, payload, requestUrl: apiPath(`/api/jobs/${jobId}/${mode}${query}`) };
    } catch (err) {
      if (!isCurrent()) return;
      panelPlotData[panelKey] = { source: "error", payload: { message: err.message } };
    }
    renderVisualizationPanel(panelKey);
    return;
  }
  try {
    if (isUmapMode(mode)) {
      await refreshUmapOptions(panelKey);
      if (!isCurrent()) return;
      const params = getDisplayFilterParams(panelKey);
      params.set("modality", modality);
      // Only the cell-type view offers these. "UMAP broad" draws reference
      // against query, and the reference is hidden whenever either choice is
      // off-default, which would leave that view with nothing to contrast.
      if (UMAP_COORD_MODES.has(mode)) {
        const colorBy = mode === "cluster" ? getPanelSelectValue(panelKey, "colorby") : "";
        const coordsKey = getPanelSelectValue(panelKey, "coords");
        if (colorBy) params.set("color_by", colorBy);
        // The X and Y fields are the coordinate control, so they always decide.
        const xField = getPanelSelectValue(panelKey, "xfield");
        const yField = getPanelSelectValue(panelKey, "yfield");
        if (xField && yField) {
          params.set("x_field", xField);
          params.set("y_field", yField);
        } else if (coordsKey) {
          params.set("coords", coordsKey);
        }
      }
      if (mode === "relative" && currentAnalysisMode === "both") {
        params.delete("x_field"); params.delete("y_field");
        params.set("coords", "X_umap_supervised");
      }
      params.set("compact", "true");
      if (mode === "relative") params.set("density", "true");
      const suffix = params.toString() ? `?${params.toString()}` : "";
      const data = await explorePayloadCache.fetch(apiPath(`/jobs/${jobId}/umap${suffix}`));
      if (!isCurrent()) return;
      panelPlotData[panelKey] = { source: "umap", payload: expandPlotColumns(data) };
      renderVisualizationPanel(panelKey);
      return;
    }

    if (mode === "marker_heatmap") {
      panelPlotData[panelKey] = { source: "marker_heatmap", payload: {} };
      renderVisualizationPanel(panelKey);
      return;
    }

    if (mode === "marker_network") {
      const population = getPanelSelectValue(panelKey, "marker-population");
      if (!population) {
        panelPlotData[panelKey] = {
          source: "marker_network",
          payload: { population: "", elements: [], message: "No marker network populations are available." },
        };
        renderVisualizationPanel(panelKey);
        return;
      }
      const data = await explorePayloadCache.fetch(apiPath(`/jobs/${jobId}/marker/network?population=${encodeURIComponent(population)}&modality=${encodeURIComponent(modality)}`));
      if (!isCurrent()) return;
      panelPlotData[panelKey] = { source: "marker_network", payload: data };
      renderVisualizationPanel(panelKey);
      return;
    }

    if (mode === "fastcomm_network") {
      if (!fastCommAvailable()) {
        panelPlotData[panelKey] = {
          source: "fastcomm_network",
          payload: { elements: [], message: currentFastCommAnalysis?.message || "Cell communication analysis is not ready." },
        };
        renderVisualizationPanel(panelKey);
        return;
      }
      const plotType = panelCommunicationPlotType(panelKey);
      const population = fastCommPlotNeedsPopulation(plotType) ? getPanelSelectValue(panelKey, "marker-population") : "";
      if (fastCommPlotNeedsPopulation(plotType) && !population) {
        panelPlotData[panelKey] = {
          source: "fastcomm_network",
          payload: { population: "", elements: [], message: "No fastComm cell states are available." },
        };
        renderVisualizationPanel(panelKey);
        return;
      }
      const params = getDisplayFilterParams(panelKey);
      params.set("population", population);
      params.set("plot_type", plotType);
      params.set("limit", "60");
      const data = await explorePayloadCache.fetch(apiPath(`/jobs/${jobId}/fastcomm/plot?${params.toString()}`));
      if (!isCurrent()) return;
      panelPlotData[panelKey] = { source: "fastcomm_network", payload: data };
      renderVisualizationPanel(panelKey);
      return;
    }

    if (mode === "grn_network") {
      const genesRaw = String(document.getElementById(panelElementId(panelKey, "grn-genes"))?.value || "");
      const genes = genesRaw.split(/[\s,]+/).map((s) => s.trim()).filter(Boolean);
      const params = new URLSearchParams();
      genes.forEach((g) => params.append("genes", g));
      params.set("sample", getPanelSelectValue(panelKey, "grn-sample"));
      params.set("cell_state", getPanelSelectValue(panelKey, "grn-cellstate"));
      params.set("threshold", String(document.getElementById(panelElementId(panelKey, "grn-threshold"))?.value || "0"));
      params.set("max_edges", getPanelSelectValue(panelKey, "grn-limit") || "25");
      const data = await explorePayloadCache.fetch(apiPath(`/jobs/${jobId}/grn/network?${params.toString()}`));
      if (!isCurrent()) return;
      populateGrnDropdowns(panelKey, data);
      panelPlotData[panelKey] = { source: "grn_network", payload: data };
      renderVisualizationPanel(panelKey);
      return;
    }

    if (requiresGeneMode(mode)) {
      const geneInput = document.getElementById(panelElementId(panelKey, "gene-query"));
      const gene = String(geneInput?.value || "").trim();
      if (!gene) {
        panelPlotData[panelKey] = {
          source: "missing_gene",
          payload: { message: "Select a molecule to render this plot.", umap: [], violin: [], gene: "", requested_gene: "" },
        };
        renderVisualizationPanel(panelKey);
        return;
      }
      const params = getDisplayFilterParams(panelKey);
      params.set("gene", gene);
      params.set("compact", "true");
      params.set("view", mode === "violin" ? "violin" : "umap");
      params.set("modality", modality);
        // One window is twice as wide, so the violin plot draws more cell states
        // rather than leaving the extra space empty.
        params.set("violin_limit", singleWindowActive() ? "30" : "10");
        // The expression UMAP draws on the same coordinate pair as the other UMAP
        // panels. Without this the control appeared but changed nothing.
        if (UMAP_COORD_MODES.has(mode)) {
          const xField = getPanelSelectValue(panelKey, "xfield");
          const yField = getPanelSelectValue(panelKey, "yfield");
          if (xField && yField) {
            params.set("x_field", xField);
            params.set("y_field", yField);
          }
        }
      const data = await explorePayloadCache.fetch(apiPath(`/jobs/${jobId}/expression?${params.toString()}`));
      if (!isCurrent()) return;
      if (data?.gene && data.gene !== gene && geneInput) {
        geneInput.value = data.gene;
      }
      panelPlotData[panelKey] = { source: "expression", payload: expandPlotColumns(data), requestUrl: apiPath(`/jobs/${jobId}/expression?${params.toString()}`) };
      renderVisualizationPanel(panelKey);
      return;
    }
  } catch (err) {
    if (!isCurrent()) return;
    panelPlotData[panelKey] = {
      source: "error",
      payload: { message: err.message || "Plot unavailable." },
    };
    renderVisualizationPanel(panelKey);
  }
}

function renderVisualizationMessage(panelKey, message, title = "Visualization unavailable") {
  resetVisualizationSurface(panelKey);
  setPanelSummary(panelKey, "");
  Plotly.newPlot(panelPlotId(panelKey), [], {
    title,
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(255,255,255,0.9)",
    height: 560,
    margin: { t: 48, l: 32, r: 32, b: 32 },
    xaxis: { visible: false },
    yaxis: { visible: false },
    annotations: [
      {
        text: message,
        x: 0.5,
        y: 0.5,
        yshift: -3,
        xref: "paper",
        yref: "paper",
        showarrow: false,
        font: { size: 15, color: "#64748b" },
        align: "center",
      },
    ],
  }, { displayModeBar: false });
}

/* The caption under a UMAP panel. It names the colour column and the embedding
 * whenever they are not the cellHarmony defaults, and says why the reference
 * atlas is missing, which otherwise reads as a drawing fault. */
function setUmapPanelSummary(panelKey, umapData) {
  if (umapData?.density) {
    const mapped = Number(umapData.density.n_cells || 0).toLocaleString();
    const reference = (umapData.reference?.length || 0).toLocaleString();
    const missing = Number(umapData.n_dropped_no_coordinate || 0);
    setPanelSummary(panelKey, `${mapped} mapped cells | ${reference} reference atlas cells (grey) | Darker red indicates greater local mapped-cell density.`
      + (missing ? ` ${missing.toLocaleString()} selected cells have no coordinates in this embedding.` : "")
      + (umapData.reference_hidden ? " Reference atlas hidden for this coordinate pair." : ""));
    return;
  }
  const parts = [];
  const filters = getDisplayFilterSummary(panelKey);
  if (filters) parts.push(`Display only: ${filters}`);
  if (umapData && umapData.reference_hidden) {
    parts.push(`Colored by ${umapData.color_label}`);
    parts.push(umapData.axes_source === "obs"
      ? `Axes: ${umapData.x_label} against ${umapData.y_label}`
      : `Coordinates: ${umapData.coords_label}`);
    parts.push("Reference atlas hidden: it carries neither this annotation nor these coordinates");
  }
  // Cells the panel could not place. Silence here would read as an absence of
  // cells rather than an absence of a recorded value.
  if (umapData && Number(umapData.n_dropped_no_coordinate) > 0) {
    parts.push(`${umapData.n_dropped_no_coordinate} of ${umapData.n_cells_selected} cells not drawn: no value on both axes`);
  }
  setPanelSummary(panelKey, parts.join(" | "));
  const unaligned = Number(umapData?.unplaced_population_counts?.Unaligned || 0);
  if (currentAnalysisMode === "both" && unaligned > 0 && umapData.color_label === "supervised_state") {
    const summary = document.getElementById(panelElementId(panelKey, "filter-summary"));
    const axes = ["xfield", "yfield"].map(name => document.getElementById(panelElementId(panelKey, name)));
    const options = axes.map((select, i) => Array.from(select?.options || []).find(option =>
      option.textContent.startsWith(`Unsupervised UMAP ${i + 1} (`)));
    if (summary && options.every(Boolean)) {
      const button = document.createElement("button");
      button.type = "button";
      button.className = "unaligned-view-btn";
      button.textContent = `Show ${unaligned} unaligned cells on unsupervised UMAP`;
      button.addEventListener("click", () => {
        axes.forEach((select, i) => { select.value = options[i].value; });
        loadVisualizationPanel(panelKey);
      });
      summary.appendChild(button);
    }
  }
}

function renderPanelUmap(panelKey, umapData, mode, dotScale, targetId = "") {
  const plotTarget = targetId || panelPlotId(panelKey);
  if (!targetId) updateBaselineFilterSummaries(panelKey);
  const traces = [];
  const layout = {
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(255,255,255,0.9)",
    height: 560,
    margin: { t: 20, l: 40, r: 20, b: 40 },
    hovermode: "closest",
    xaxis: { showgrid: false, zeroline: false },
    yaxis: { showgrid: false, zeroline: false },
  };
  if (mode === "frequency") {
    const sampleField = String(umapData.sample_field || "sample").trim() || "sample";
    const queryPoints = (umapData.frequency_counts || umapData.query || []).filter((point) => String(point.sample || "").trim());
    if (!queryPoints.length) {
      Plotly.newPlot(plotTarget, [], {
        ...layout,
        title: "Cell frequency",
        xaxis: { visible: false },
        yaxis: { visible: false },
        annotations: [
          {
            text: "Sample labels were not available for this job.",
            x: 0.5,
            y: 0.5,
            xref: "paper",
            yref: "paper",
            showarrow: false,
            font: { size: 15, color: "#64748b" },
          },
        ],
      });
      return;
    }

    const colorMap = buildPlotPopulationColors(umapData);
    const countsBySample = new Map();
    queryPoints.forEach((point) => {
      const sample = String(point.sample || "").trim();
      const population = String(point.population || "").trim();
      if (!sample || !population) {
        return;
      }
      let sampleMap = countsBySample.get(sample);
      if (!sampleMap) {
        sampleMap = new Map();
        countsBySample.set(sample, sampleMap);
      }
      sampleMap.set(population, (sampleMap.get(population) || 0) + (point.cells || 1));
    });

    const populationStats = new Map();
    countsBySample.forEach((sampleMap, sample) => {
      let total = 0;
      sampleMap.forEach((count) => {
        total += count;
      });
      if (!(total > 0)) {
        return;
      }
      sampleMap.forEach((count, population) => {
        const fraction = count / total;
        let entry = populationStats.get(population);
        if (!entry) {
          entry = { totalFraction: 0, sampleFractions: [] };
          populationStats.set(population, entry);
        }
        entry.totalFraction += fraction;
        entry.sampleFractions.push({ sample, fraction, count, total });
      });
    });

    const ranked = [...populationStats.entries()]
      .map(([population, entry]) => ({
        population,
        meanFraction: entry.sampleFractions.length ? entry.totalFraction / entry.sampleFractions.length : 0,
        sampleFractions: entry.sampleFractions,
      }))
      .sort((a, b) => b.meanFraction - a.meanFraction || a.population.localeCompare(b.population));
    const maxLabelLength = ranked.reduce((maxLength, entry) => Math.max(maxLength, String(entry.population || "").length), 0);
    // 120 px held reference cell types; predicted state names such as
    // "Alveolar macrophages sub-cluster 1_c13" need about 5.6 px per character at 9 px.
    const leftMargin = Math.max(70, Math.min(360, 24 + maxLabelLength * 5.6));

    Plotly.newPlot(plotTarget, [
      {
        type: "bar",
        orientation: "h",
        y: ranked.map((entry) => entry.population),
        x: ranked.map((entry) => entry.meanFraction),
        customdata: ranked.map((entry) => [
          entry.sampleFractions
            .sort((a, b) => b.fraction - a.fraction || a.sample.localeCompare(b.sample))
            .map((item) => `${item.sample}: ${(item.fraction * 100).toFixed(1)}% (${item.count}/${item.total})`)
            .join("<br>"),
        ]),
        marker: {
          color: ranked.map((entry) => colorMap.get(entry.population)),
        },
        hovertemplate: "%{y}<br>Mean normalized frequency=%{x:.3f}<br>%{customdata[0]}<extra></extra>",
      },
    ], {
      ...layout,
      title: "Cell frequency",
      height: Math.max(320, ranked.length * 17 + 90),
      margin: { t: 36, l: leftMargin, r: 20, b: 40 },
      xaxis: {
        title: `Mean fraction of filtered cells per ${sampleField}`,
        range: [0, 1],
        tickformat: ".0%",
        showgrid: false,
        zeroline: false,
      },
      yaxis: {
        tickmode: "array",
        tickvals: ranked.map((entry) => entry.population),
        ticktext: ranked.map((entry) => entry.population),
        tickfont: { size: 9 },
        automargin: false,
        autorange: "reversed",
        showgrid: false,
        zeroline: false,
      },
    });
    return;
  }
  if (mode === "relative") {
    const density = umapData.density || {};
    const colors = density.colors || ["#fee5d9", "#fcae91", "#fb6a4a", "#cb181d", "#67000d"];
    // Draw dense cells last, without changing the supplied coordinates or the
    // cached point order used by other views and sample filters.
    const points = [...umapData.query].sort((a, b) => (a.density_percent || 0) - (b.density_percent || 0));
    traces.push({
      x: umapData.reference.map((p) => p.x),
      y: umapData.reference.map((p) => p.y),
      text: umapData.reference.map((p) => `${p.barcode}<br>${p.population}`),
      mode: "markers",
      type: "scattergl",
      marker: { color: "#dedede", size: Math.max(.6, dotScale), opacity: .45 },
      name: "Reference atlas", showlegend: false,
      hovertemplate: "%{text}<extra>Reference atlas</extra>",
    });
    traces.push({
      x: points.map((p) => p.x),
      y: points.map((p) => p.y),
      text: points.map((p) => `${p.barcode}<br>${p.population}`),
      customdata: points.map((p) => Number(p.density_percent || 0)),
      mode: "markers",
      type: "scattergl",
      marker: { color: points.map((p) => Number(p.density_percent || 0)), size: 2 * dotScale,
        colorscale: colors.map((color, index) => [index / (colors.length - 1), color]),
        cmin: 0, cmax: Math.max(Number(density.color_max || 0), 1e-12),
        showscale: points.length > 0,
        colorbar: {title: {text: "Local density (%)"}, thickness: 12, len: .65}},
      name: "Mapped cells", showlegend: false,
      hovertemplate: "%{text}<br>Local density=%{customdata:.4g}%<extra>Mapped cells</extra>",
    });
    Object.assign(layout, buildParentUmapAxes(umapData, [...umapData.reference,...umapData.query]));
    layout.xaxis.visible = false;
    layout.yaxis.visible = false;
    layout.yaxis.scaleanchor = "x";
    layout.yaxis.scaleratio = 1;
    layout.xaxis.constrain = "domain";
    layout.yaxis.constrain = "domain";
    layout.annotations = [];
    layout.showlegend = false;
    layout.margin = { t: 12, l: 8, r: 80, b: 12 };
    if (!targetId) {
      setUmapPanelSummary(panelKey, umapData);
    }
    Plotly.newPlot(plotTarget, traces, layout);
    return;
  }
  if (!targetId) setUmapPanelSummary(panelKey, umapData);
  const populations = buildStableUmapPopulationOrder(umapData);
  const colorMap = buildPlotPopulationColors(umapData);
  const labelPoints = relaxReferencePreviewLabels(
    buildPopulationCentroids(umapData.query),
    umapData.query,
    document.getElementById(plotTarget)
  );
  traces.push({
    x: umapData.reference.map((p) => p.x),
    y: umapData.reference.map((p) => p.y),
    text: umapData.reference.map((p) => `${p.barcode}<br>${p.population}`),
    mode: "markers",
    type: "scattergl",
    marker: { color: "#e5e7eb", size: Math.max(0.5, 1 * dotScale), opacity: 0.3 },
    name: "Reference",
    showlegend: false,
  });
  traces.push({
    x: umapData.query.map((p) => p.x),
    y: umapData.query.map((p) => p.y),
    text: umapData.query.map((p) => `${p.barcode}<br>${p.population}`),
    mode: "markers",
    type: "scattergl",
    marker: {
      size: 2 * dotScale,
      opacity: 0.5,
      color: umapData.query.map((p) => colorMap.get(p.population)),
    },
    showlegend: false,
    name: "Query",
  });
  layout.annotations = labelPoints.map((label) => ({
    x: label.x,
    y: label.y,
    text: label.population,
    showarrow: false,
    xref: "x",
    yref: "y",
    xanchor: "center",
    yanchor: "middle",
    font: { size: 11, color: "#0f172a" },
    bgcolor: "rgba(255,255,255,0)",
    opacity: 1,
  }));
  const unaligned = Number(umapData.unplaced_population_counts?.Unaligned || 0);
  if (currentAnalysisMode === "both" && unaligned > 0 && umapData.color_label === "supervised_state") {
    layout.annotations.push({text: `Unaligned: ${unaligned} retained cells<br>No coordinates in this embedding`,
      x: 0, y: 1, xref: "paper", yref: "paper", xanchor: "left", yanchor: "top",
      showarrow: false, align: "left", font: {size: 11, color: "#64748b"}, bgcolor: "rgba(255,255,255,0.9)"});
  }
  if (umapData.axes_source === "obs") {
    // A UMAP hides its tick labels because the numbers mean nothing. A metadata
    // axis is the opposite: the value is the point of the plot, so it is
    // labelled and its ticks are shown.
    layout.xaxis = { ...buildParentUmapAxes(umapData,umapData.query).xaxis, showticklabels: true, ticks: "outside", title: { text: umapData.x_label, font: { size: 12 } } };
    layout.yaxis = { ...buildParentUmapAxes(umapData,umapData.query).yaxis, showticklabels: true, ticks: "outside", title: { text: umapData.y_label, font: { size: 12 } } };
    layout.margin = { t: 20, l: 60, r: 20, b: 55 };
  } else {
    Object.assign(layout, buildParentUmapAxes(umapData, [...umapData.reference,...umapData.query]));
  }
  Plotly.newPlot(plotTarget, traces, layout);
}

function renderPanelExpression(panelKey, expressionData, mode, dotScale, targetId = "") {
  const plotTarget = targetId || panelPlotId(panelKey);
  const resetSurface = () => targetId ? Plotly.purge(plotTarget) : resetVisualizationSurface(panelKey);
  if (!targetId) updateBaselineFilterSummaries(panelKey);
  const displayGene = featureDisplayName(expressionData?.gene, expressionData?.modality);
  const valueLabel = measurementLabel(expressionData?.modality);
  if (!expressionData?.umap?.length && !expressionData?.violin?.length) {
    if (targetId) { document.getElementById(targetId).textContent = expressionData?.message || "No values available for this selection."; return; }
    renderVisualizationMessage(
      panelKey,
      expressionData?.message || `Gene '${expressionData?.requested_gene || expressionData?.gene || ""}' was not found.`,
      `${expressionData?.requested_gene || expressionData?.gene || "gene"} expression`,
    );
    return;
  }
  if (mode === "violin") {
    resetSurface();
    if (expressionData.source === "reference") {
      const trace = {
        type: "bar",
        x: expressionData.violin.map((entry) => entry.population),
        y: expressionData.violin.map((entry) => entry.mean),
        marker: { color: "#475569", opacity: 0.85 },
      };
      Plotly.newPlot(plotTarget, [trace], {
        title: `${displayGene} (reference centroid expression, top 10 states)`,
        paper_bgcolor: "rgba(0,0,0,0)",
        plot_bgcolor: "rgba(255,255,255,0.9)",
        height: 560,
        margin: { t: 36, l: 48, r: 20, b: 120 },
      });
      return;
    }
    const globalMin = Number(expressionData.global_min ?? 0);
    let globalMax = Number(expressionData.global_max ?? 0);
    if (!(Number.isFinite(globalMax) && Number.isFinite(globalMin))) {
      globalMax = 0;
    }
    if (!(globalMax > globalMin)) {
      globalMax = globalMin + 1e-9;
    }
    const yPad = Math.max((globalMax - globalMin) * 0.04, 0.05);
    const violinTraces = expressionData.violin.map((entry) => ({
      type: "violin",
      hovertemplate: `${featureHover(expressionData.gene, expressionData.modality)}<br>%{y:.3f}<extra>%{fullData.name}</extra>`,
      name: entry.population,
      y: entry.values,
      box: { visible: false },
      meanline: { visible: true },
      points: "all",
      jitter: 0.3,
      pointpos: 0,
      marker: { size: 3 * dotScale, opacity: 0.55 },
    }));
    Plotly.newPlot(plotTarget, violinTraces, {
      title: `${displayGene} (top 10 states by mean)`,
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(255,255,255,0.9)",
      height: 560,
      margin: { t: 36, l: 48, r: 20, b: 120 },
      yaxis: { title: valueLabel, range: [globalMin - yPad, globalMax + yPad] },
    });
    return;
  }
  const zeroPoints = expressionData.umap.filter((p) => Number(p.value) === 0);
  const expressedPoints = expressionData.umap
    .filter((p) => Number.isFinite(Number(p.value)) && Number(p.value) !== 0)
    .sort((a, b) => Number(a.value) - Number(b.value));
  const traces = [];
  if (zeroPoints.length) {
    traces.push({
      x: zeroPoints.map((p) => p.x),
      y: zeroPoints.map((p) => p.y),
      text: zeroPoints.map((p) => `${p.barcode}<br>${p.population}<br>${featureHover(expressionData.gene, expressionData.modality)}: 0.000`),
      mode: "markers",
      type: "scattergl",
      marker: {
        size: 2 * dotScale,
        color: "#e5e7eb",
        opacity: 0.9,
      },
      hoverinfo: "text",
      name: `${displayGene} = 0`,
      showlegend: false,
    });
  }
  if (expressedPoints.length) {
    let minValue = Number(expressionData.global_min ?? expressedPoints[0].value);
    let maxValue = Number(expressionData.global_max ?? expressedPoints[expressedPoints.length - 1].value);
    if (!(Number.isFinite(minValue))) {
      minValue = Number(expressedPoints[0].value);
    }
    if (!(Number.isFinite(maxValue))) {
      maxValue = Number(expressedPoints[expressedPoints.length - 1].value);
    }
    if (!(maxValue > minValue)) {
      maxValue = minValue + 1e-9;
    }
    const normalizedModality = normalizeModalityId(expressionData?.modality);
    const useImputedPalette = normalizedModality === "lipids" || normalizedModality === "adt" || normalizedModality === "metabolite" || normalizedModality === "lipid" || normalizedModality === "grn" || normalizedModality === "grn_tf";
    const colorscale = useImputedPalette
      ? [
          [0.0, "#2563eb"],
          [0.5, "#fde047"],
          [1.0, "#dc2626"],
        ]
      : [
          [0.0, "#f3f4f6"],
          [0.15, "#fecaca"],
          [0.35, "#fca5a5"],
          [0.6, "#ef4444"],
          [1.0, "#b91c1c"],
        ];
    const binCount = Math.min(12, Math.max(4, Math.ceil(Math.sqrt(expressedPoints.length / 2500))));
    const step = Math.max(1, Math.ceil(expressedPoints.length / binCount));
    for (let start = 0; start < expressedPoints.length; start += step) {
      const bin = expressedPoints.slice(start, Math.min(start + step, expressedPoints.length));
      traces.push({
        x: bin.map((p) => p.x),
        y: bin.map((p) => p.y),
        text: bin.map((p) => `${p.barcode}<br>${p.population}<br>${featureHover(expressionData.gene, expressionData.modality)}: ${p.value.toFixed(3)}`),
        mode: "markers",
        type: "scattergl",
        marker: {
          size: 2 * dotScale,
          color: bin.map((p) => p.value),
          colorscale,
          cmin: minValue,
          cmax: maxValue,
          showscale: start + step >= expressedPoints.length,
          colorbar: start + step >= expressedPoints.length ? { title: displayGene } : undefined,
        },
        name: displayGene,
        showlegend: false,
      });
    }
  }
  const expressionLayout = {
    title: expressionData.source === "reference"
      ? `${displayGene} reference expression`
      : `${displayGene} ${valueLabel.charAt(0).toLowerCase() + valueLabel.slice(1)}`,
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(255,255,255,0.9)",
    height: 560,
    margin: { t: 36, l: 48, r: 20, b: 40 },
    xaxis: { showgrid: false, zeroline: false },
    yaxis: { showgrid: false, zeroline: false },
    annotations: [],
  };
  if (expressionData.message) {
    expressionLayout.annotations.push({
      text: expressionData.message,
      x: 0.5,
      y: 1.08,
      xref: "paper",
      yref: "paper",
      showarrow: false,
      font: { size: 12, color: "#64748b" },
    });
  }
  Object.assign(expressionLayout, buildParentUmapAxes(expressionData, expressionData.umap));
  resetSurface();
  Plotly.newPlot(plotTarget, traces, expressionLayout);
}

function renderVisualizationPanel(panelKey) {
  const mode = getPanelSelectValue(panelKey, "mode");
  const data = panelPlotData[panelKey];
  const reusable = data?.requestUrl && ((mode === "violin" && data.source === "expression")
    || (mode === "dotplot" && data.source === "dotplot"));
  const key = reusable ? `${panelKey}|${explorePayloadCache.generation}|${mode}|${getPlotDotScale()}|${singleWindowActive()}|${data.requestUrl}` : "";
  if (key && restorePanelFigure(panelKey, key)) {
    hideMarkerHeatmapView(panelKey);
    document.getElementById(panelPlotId(panelKey)).classList.remove("hidden");
    if (mode === "violin") updateBaselineFilterSummaries(panelKey);
    else setPanelSummary(panelKey, "");
    return;
  }
  parkPanelFigure(panelKey);
  drawVisualizationPanel(panelKey);
  if (key) {
    const points = mode === "violin" ? (data.payload.violin || []).reduce((n, state) => n + (state.values?.length || 0), 0)
      : (data.payload.genes?.length || 0) * (data.payload.states?.length || 0);
    document.getElementById(panelPlotId(panelKey))._reusableFigure = {key, bytes: points * 1024 + 4 * 1024 * 1024};
  }
}

function drawVisualizationPanel(panelKey) {
  const mode = getPanelSelectValue(panelKey, "mode");
  if (mode !== "marker_heatmap") {
    hideMarkerHeatmapView(panelKey);
    document.getElementById(panelPlotId(panelKey))?.classList.remove("hidden");
  }
  // Integrated views own their live SVG/Cytoscape state. Repainting an old
  // expression payload here replaces a pathway when the window count changes.
  if (mode.startsWith("integrated_")) {
    document.getElementById(panelPlotId(panelKey))?._integratedResize?.();
    return;
  }
  // Leaving an integrated view: its controls and figure live in this panel's host, and the
  // UMAP and Cell frequency branches below draw with Plotly without clearing it, so a
  // pathway opened from Chat stayed under the next plot. Clear it first.
  if (document.getElementById(panelPlotId(panelKey))?.classList.contains("integrated-view")) {
    resetVisualizationSurface(panelKey);
  }
  const data = panelPlotData[panelKey];

  if (mode === "goelite_biomarkers") {
    resetVisualizationSurface(panelKey);
    if (!data || data.source === "error") renderVisualizationMessage(panelKey,data?.payload?.message || "BioMarkers unavailable.");
    else {renderGoeliteBiomarkers(panelKey,data.payload); setPanelSummary(panelKey,data.payload.message || "ICGS3 BioMarkers enrichment; hypergeometric p and BH FDR across every cluster and term. This predicts annotation from marker overlap.");}
    return;
  }
  if (mode === "cluster_associations") {
    if (!data || data.source === "error") {
      renderVisualizationMessage(panelKey, data?.payload?.message || "Cluster associations unavailable.");
      return;
    }
    resetVisualizationSurface(panelKey);
    renderClusterAssociations(panelKey, data.payload);
    return;
  }

  // Gene-set figures are drawn from their own payload, not the expression one.
  if (GENE_SET_MODES.has(mode)) {
    if (!data || data.source === "error") {
      renderVisualizationMessage(panelKey,
        (data && data.payload && data.payload.message) || "Enter a gene set to draw this plot.");
      return;
    }
    resetVisualizationSurface(panelKey);
    setPanelSummary(panelKey, "");
    if (mode === "combplot") {
      renderCombPlotFigure(panelPlotId(panelKey), data.payload || {});
      const sampling = data.payload?.sampling;
      setPanelSummary(panelKey, sampling ? sampling.description : "");
    }
    else renderDotPlotFigure(panelPlotId(panelKey), data.payload || {});
    return;
  }
  const dotScale = getPlotDotScale();
  if (!data) {
    renderVisualizationMessage(panelKey, "Complete an alignment to visualize results.");
    return;
  }
  if (data.source === "error") {
    renderVisualizationMessage(panelKey, data.payload?.message || "Plot unavailable.");
    return;
  }
  if (mode === "marker_heatmap") {
    const jobId = document.getElementById("results-job-id").value.trim();
    const featureLabel = String(modalityDefinition(panelModality(panelKey)).feature_label || "gene");
    setPanelSummary(panelKey, `Marker heatmap view uses the exported ${featureLabel} marker analysis matrix.`);
    if (!jobId || !markerHeatmapAvailable(panelKey)) {
      renderVisualizationMessage(panelKey, "Marker heatmap output is unavailable for this job.", "MarkerHeatmap");
      return;
    }
    renderMarkerHeatmapViewer(jobId, panelKey);
    return;
  }
  if (mode === "marker_network") {
    const population = String(data.payload?.population || getPanelSelectValue(panelKey, "marker-population") || "").trim();
    setPanelSummary(panelKey, population ? `Marker network view for ${population}.` : "Marker network view.");
    if (!(data.payload?.elements || []).length) {
      renderVisualizationMessage(panelKey, data.payload?.message || "Marker network unavailable.", population ? `${population} marker network` : "MarkerNetwork");
      return;
    }
    renderExpressionNetwork(panelKey, data.payload);
    return;
  }
  if (mode === "grn_network") {
    const p = data.payload || {};
    const description = document.getElementById(panelElementId(panelKey, "grn-description"));
    if (description) description.textContent = grnNetworkDescription(p);
    setPanelSummary(panelKey, "Yellow diamond = TF; red circle = target; dark outline = your selected gene. Colors identify node roles. Arrow = TF → target. Width scales with |mean score| within this graph; hover for scores. These predictions do not indicate activation/repression or marker up/down regulation.");
    if (!(p.elements || []).length) {
      renderVisualizationMessage(panelKey, p.message || "No GRN edges matched.", "GRN edges");
      return;
    }
    renderExpressionNetwork(panelKey, p);
    return;
  }
  if (mode === "fastcomm_network") {
    const population = String(data.payload?.population || getPanelSelectValue(panelKey, "marker-population") || "").trim();
    const plotType = data.payload?.plot_type || panelCommunicationPlotType(panelKey);
    const plotLabel = (FASTCOMM_PLOT_OPTIONS.find((entry) => entry.id === plotType) || {}).label || "Cell communication";
    setPanelSummary(panelKey, population ? `${plotLabel} for ${population}.` : plotLabel);
    const hasNetwork = (data.payload?.elements || []).length > 0;
    const hasRows = (data.payload?.rows || []).length > 0;
    const hasPoints = (data.payload?.points || []).length > 0;
    const hasHeatmap = (data.payload?.z || []).length > 0;
    if (!hasNetwork && !hasRows && !hasPoints && !hasHeatmap) {
      renderVisualizationMessage(panelKey, data.payload?.message || "Cell communication plot unavailable.", population ? `${population} cell communication` : "Cell communication");
      return;
    }
    renderFastCommPlot(panelKey, data.payload);
    return;
  }
  if (isUmapMode(mode)) {
    renderPanelUmap(panelKey, data.payload || {}, mode, dotScale);
    return;
  }
  renderPanelExpression(panelKey, data.payload || {}, mode, dotScale);
}

async function refreshResults() {
  await Promise.all(VISUALIZATION_PANELS.map((panelKey) => loadVisualizationPanel(panelKey)));
}

async function downloadVisualizationImage(panelKey) {
  const jobId = document.getElementById("results-job-id").value.trim();
  const mode = getPanelSelectValue(panelKey, "mode");
  const modality = panelModality(panelKey);
  if (jobId && mode?.startsWith("integrated_")) {
    try {await document.getElementById(panelPlotId(panelKey))._integratedPdf?.();}
    catch(error){showDownloadError(error);}return;
  }
  if (!jobId || !mode || !panelPlotData[panelKey]) {
    return;
  }
  if (mode === "marker_heatmap") {
    const params = getDisplayFilterParams(panelKey);
    params.set("modality", modality);
    params.set("cells_per_sample", String(panelCellsPerSample(panelKey)));
    window.open(apiPath(`/jobs/${jobId}/marker/heatmap.pdf?${params.toString()}`), "_blank");
    return;
  }
  if (mode === "marker_network") {
    const population = getPanelSelectValue(panelKey, "marker-population");
    if (!population) {
      return;
    }
    window.open(apiPath(`/jobs/${jobId}/marker/network/pdf?population=${encodeURIComponent(population)}&modality=${encodeURIComponent(modality)}`), "_blank");
    return;
  }
  if (mode === "fastcomm_network") {
    const cy = expressionCyByPanel[panelKey];
    const plotType = panelCommunicationPlotType(panelKey);
    if (cy) {
      try {
        await ensureCytoscapeSvgLoaded();
        await saveSvgMarkupAsPdf(fastCommNetworkSvg(cy, panelPlotData[panelKey]?.payload || {}),
          buildPdfFilename([jobId, panelKey, plotType], plotType),
          String(panelPlotData[panelKey]?.payload?.caption || ""));
      } catch (err) {
        showDownloadError(err);
      }
      return;
    }
    await exportPlotlyElementToVectorPdf(
      panelPlotId(panelKey),
      buildPdfFilename([jobId, panelKey, plotType], plotType),
    );
    return;
  }
  if (mode === "grn_network") {
    const cy = expressionCyByPanel[panelKey];
    if (!cy) return;
    try {
      await ensureCytoscapeSvgLoaded();
      await saveSvgMarkupAsPdf(cy.svg({ scale: 1, full: true }),
        buildPdfFilename([jobId, panelKey, getPanelSelectValue(panelKey, "grn-cellstate"), "grn_edges"], "grn_edges"),
        grnNetworkDescription(panelPlotData[panelKey]?.payload || {}) + " "
          + document.getElementById(panelElementId(panelKey, "filter-summary")).textContent);
    } catch (error) {
      showDownloadError(error);
    }
    return;
  }
  try {
    const gene = getPanelSelectValue(panelKey, "gene-query");
    await exportPlotlyElementToVectorPdf(
      panelPlotId(panelKey),
      buildPdfFilename([jobId, panelKey, panelModeLabel(mode), gene || "gene"], panelModeLabel(mode)),
    );
  } catch (error) {
    console.error(error);
    showDownloadError(error);
  }
}

async function downloadDifferentialLeftPdf() {
  const jobId = document.getElementById("results-job-id").value.trim();
  const state = currentDifferentialState;
  if (!jobId || !state || state.status !== "completed") {
    return;
  }
  const mode = document.getElementById("differential-viz-mode").value;
  const population = document.getElementById("differential-result-population").value;
  if (mode === "summary") {
    window.open(apiPath(`/jobs/${jobId}/differential/interactive/pdf?mode=summary`), "_blank");
    return;
  }
  if (!population) {
    return;
  }
  if (mode.startsWith("integrated_")) {
    try {await document.getElementById("differential-plot-area")._integratedPdf?.();}
    catch(error){showDownloadError(error);}return;
  }
  if (mode === "table") {
    const plot = document.getElementById("differential-plot-area");
    if (plot && plot.data && plot.layout) {
      try {
        await exportPlotlyElementToVectorPdf(
          plot,
          buildPdfFilename([jobId, population, "differential_interaction_table"], "differential_interaction_table"),
        );
        return;
      } catch (error) {
        console.error(error);
        showDownloadError(error);
        return;
      }
    }
  }
  // The server PDF renderer reads the whole differential result and knows nothing about
  // the gene filter. With a filter on, export what the screen shows instead, so the PDF
  // and the view always carry the same genes.
  if (String(currentDifferentialGeneFilter || "").trim()) {
    const filterTag = `filtered_${String(currentDifferentialGeneFilter).trim()}`;
    try {
      if (mode === "network") {
        await exportCytoscapeToVectorPdf(
          differentialCy,
          buildPdfFilename([jobId, population, mode, filterTag], mode),
        );
      } else {
        await exportPlotlyElementToVectorPdf(
          document.getElementById("differential-plot-area"),
          buildPdfFilename([jobId, population, mode, filterTag], mode),
        );
      }
      return;
    } catch (error) {
      console.error(error);
      showDownloadError(error);
      return;
    }
  }
  window.open(
    apiPath(`/jobs/${jobId}/differential/interactive/pdf?mode=${encodeURIComponent(mode)}&population=${encodeURIComponent(population)}`),
    "_blank",
  );
}

async function downloadDifferentialGenePdf() {
  const jobId = document.getElementById("results-job-id").value.trim();
  if (!jobId || !currentDifferentialGene) {
    return;
  }
  const plot = document.getElementById("differential-gene-plot");
  if (plot && plot.data && plot.layout) {
    try {
      await exportPlotlyElementToVectorPdf(
        plot,
        buildPdfFilename([jobId, currentDifferentialPopulation || "population", currentDifferentialGene, "gene_detail"], "gene_detail"),
      );
      return;
    } catch (error) {
      console.error(error);
      showDownloadError(error);
      return;
    }
  }
  let pdfUrl = `/jobs/${jobId}/differential/interactive/gene/pdf?population=${encodeURIComponent(currentDifferentialPopulation)}&gene=${encodeURIComponent(currentDifferentialGene)}`;
  if (currentDifferentialInteraction) {
    const role = currentDifferentialFeatureRole;
    const featureSymbol = role === "receptor"
      ? currentDifferentialInteraction.receptor
      : currentDifferentialInteraction.ligand;
    if (featureSymbol) {
      pdfUrl += `&feature=${encodeURIComponent(featureSymbol)}`;
    }
  }
  window.open(apiPath(pdfUrl), "_blank");
}

let activeExplorerTab = "run";

function initExplorerSandbox() {
  const buttons = Array.from(document.querySelectorAll(".workspace-tab-btn"));
  buttons.forEach((button) => {
    button.addEventListener("click", () => {
      const tab = String(button.dataset.tab || "run");
      setExplorerTab(tab);
    });
  });
  setExplorerTab("run");
}

function setExplorerTab(tab) {
  if (tab === "explore" && !areExploreResultsReady()) {
    tab = "run";
  }
  if (tab === "differential" && currentJobStatus !== "completed") {
    tab = "run";
  }
  const tabChanged = activeExplorerTab !== tab;
  activeExplorerTab = tab;
  document.querySelectorAll(".workspace-tab-btn").forEach((button) => {
    button.classList.toggle("active", button.dataset.tab === tab);
  });
  document.querySelectorAll(".workspace-panel").forEach((panel) => {
    panel.classList.toggle("active", panel.dataset.tabPanel === tab);
  });
  if (tabChanged && tab === "explore") {
    // Initial plots are prepared while the workspace is hidden. Resize only
    // after it is visible, so restored plots fit the actual panel dimensions.
    requestAnimationFrame(() => {
      VISUALIZATION_PANELS.forEach((panelKey) => {
        const plot = document.getElementById(panelPlotId(panelKey));
        if (plot?.data?.length && plot.offsetWidth && plot.offsetHeight) {
          Plotly.Plots.resize(plot);
        }
      });
    });
  }
}

function syncExplorerWorkspace(preferredTab = null) {
  const baseline = document.getElementById("baseline-results-view");
  const differential = document.getElementById("differential-results-view");
  const hasBaseline = Boolean(baseline && !baseline.classList.contains("hidden"));
  const hasDifferential = Boolean(differential && !differential.classList.contains("hidden"));

  if (preferredTab === "run") {
    setExplorerTab("run");
    return;
  }

  if (preferredTab === "differential") {
    setExplorerTab("differential");
    return;
  }
  if (preferredTab === "explore" && hasBaseline) {
    setExplorerTab("explore");
    return;
  }
  if (!hasBaseline && !hasDifferential && activeExplorerTab === "explore") {
      setExplorerTab("run");
  }
}

/* ---------------------------------------------------------------------------
 * Window count, gene-set plot types and the Chat tab.
 *
 * These are scALABLE features, not viewer overrides: the upload workflow and any
 * precomputed bundle get the same controls from this file.
 * ------------------------------------------------------------------------ */

/* Windows = 2 | 1. The results grid is two equal columns, so a plot that runs
 * across every cell state has half the page. Choosing 1 hides panel 2 and lets
 * panel 1 span the full width. Panel 2 is hidden, never reset, so its plot and
 * its settings are unchanged when the count goes back to 2. */
/* Whether the results grid is currently showing a single window. */
function singleWindowActive() {
  const view = document.getElementById("baseline-results-view");
  return Boolean(view && view.classList.contains("single-window"));
}

function applyWindowCount(count) {
  const view = document.getElementById("baseline-results-view");
  if (!view) return;
  view.classList.toggle("single-window", count === 1);
  // A Plotly figure is drawn to the width the panel had, so both panels are
  // redrawn at the new one.
  if (typeof renderVisualizationPanel === "function") {
    renderVisualizationPanel("viz1");
    if (count === 2) renderVisualizationPanel("viz2");
  }
}

function initWindowCount() {
  const select = document.getElementById("viz-window-count");
  if (!select || select.dataset.wired === "1") return;
  select.dataset.wired = "1";
  select.addEventListener("change", () => {
    applyWindowCount(Number(select.value) === 1 ? 1 : 2);
  });
}

/* Gene symbols out of whatever the user pasted: an Excel column arrives newline
 * separated, a row tab separated, and people also type commas and spaces.
 * Duplicates are dropped and order is kept, so the plot reads in the order the
 * genes were listed. */
function parseGeneSet(text) {
  const seen = new Set();
  const out = [];
  String(text || "").split(/[\s,;|]+/).forEach((part) => {
    const gene = part.trim().replace(/^["']|["']$/g, "");
    if (gene && !seen.has(gene)) { seen.add(gene); out.push(gene); }
  });
  return out;
}

function panelGeneSet(panelKey) {
  const box = document.getElementById(panelElementId(panelKey, "geneset"));
  return parseGeneSet(box ? box.value : "");
}

function panelCombUnit(panelKey) {
  return document.getElementById(panelElementId(panelKey, "combunit"))?.value === "donor" ? "donor" : "cells";
}

function panelCombMinCells(panelKey) {
  const select = document.getElementById(panelElementId(panelKey, "combmin"));
  const value = Number(select && select.value);
  return Number.isFinite(value) && value > 0 ? value : 5;
}

function initGeneSetBoxes() {
  VISUALIZATION_PANELS.forEach((panelKey) => {
    const box = document.getElementById(panelElementId(panelKey, "geneset"));
    const min = document.getElementById(panelElementId(panelKey, "combmin"));
    const unit = document.getElementById(panelElementId(panelKey, "combunit"));
    if (unit && unit.dataset.wired !== "1") {
      unit.dataset.wired = "1";
      unit.addEventListener("change", () => {
        updateExpressionModeOptions();
        loadVisualizationPanel(panelKey);
      });
    }
    if (box && box.dataset.wired !== "1") {
      box.dataset.wired = "1";
      let timer = null;
      box.addEventListener("input", () => {
        window.clearTimeout(timer);
        timer = window.setTimeout(() => loadVisualizationPanel(panelKey), 600);
      });
    }
    if (min && min.dataset.wired !== "1") {
      min.dataset.wired = "1";
      min.addEventListener("change", () => loadVisualizationPanel(panelKey));
    }
  });
}

/* The Chat tab.
 *
 * The question goes to /api/jobs/{id}/chat. That route asks the LungMAP
 * assistant to read the sentence into one of a few supported queries, then runs
 * the query here and returns real numbers. The model never sees the data, so
 * nothing on this panel is a generated statistic.
 */
let chatLastResult = null;
let chatRequest = 0;
let chatPlotRequest = 0;
let chatController = null;
let chatPendingRequest = null;

function ensureBiologySummaryButton() {
  const ask=document.querySelector(".chat-ask");
  if(!ask)return;
  let button=document.getElementById("chat-ai-summary");
  let row=document.querySelector(".chat-summary-action");
  if(!row){row=document.createElement("div");row.className="chat-summary-action";ask.after(row);}
  if(!button){button=document.createElement("button");button.id="chat-ai-summary";button.type="button";}
  if(button.parentElement!==row)row.append(button);
  button.className="ai-summary-btn";
  if(!button.querySelector("picture")){
    const picture=document.createElement("picture");picture.setAttribute("aria-hidden","true");
    const source=document.createElement("source");source.media="(prefers-reduced-motion: reduce)";source.srcset=apiPath("/static/ai-summary.png");
    const img=document.createElement("img");img.src=apiPath("/static/ai-summary.gif");img.alt="";img.width=32;img.height=32;
    picture.append(source,img);const label=document.createElement("span");label.textContent="AI summary";button.replaceChildren(picture,label);
  }
  if(button.dataset.wired!=="1"){button.addEventListener("click",askBiologySummary);button.dataset.wired="1";}
  button.disabled=currentJobStatus!=="completed" || button.getAttribute("aria-busy")==="true";
}

function initChatTab() {
  ensureBiologySummaryButton();
  const send = document.getElementById("chat-send");
  if (!send || send.dataset.wired === "1") return;
  send.dataset.wired = "1";
  send.addEventListener("click", askChat);

  const box = document.getElementById("chat-question");
  if (box) {
    box.addEventListener("keydown", (event) => {
      if (event.key === "Enter" && !event.shiftKey) { event.preventDefault(); askChat(); }
    });
  }
  document.querySelectorAll(".chat-example").forEach((example) => {
    example.addEventListener("click", () => {
      document.getElementById("chat-question").value = example.textContent;
      askChat();
    });
  });
  const views = document.getElementById("chat-views");
  if (views) {
    views.querySelectorAll("button").forEach((view) => {
      view.addEventListener("click", () => {
        views.querySelectorAll("button").forEach((b) => b.classList.remove("active"));
        view.classList.add("active");
        const wantsPlot = view.dataset.view === "plot";
        document.getElementById("chat-plot").classList.toggle("hidden", !wantsPlot);
        document.getElementById("chat-table").classList.toggle("hidden", wantsPlot);
        if (wantsPlot) drawChatPlot();
      });
    });
  }
}

/* The Chat examples, built by the server from this job's reference and its own
 * cell states. The tab shipped eight fixed lung sentences, so a bone-marrow job
 * offered AT2 and COPD questions that its data cannot answer. */
async function loadChatExamples(jobId) {
  const host = document.getElementById("chat-examples");
  const box = document.getElementById("chat-question");
  if (!host || !jobId) return;
  const generation = explorePayloadCache.generation;
  try {
    const response = await fetch(apiPath(`/jobs/${jobId}/chat-examples`));
    const data = await response.json();
    if (generation !== explorePayloadCache.generation || jobId !== getResultsJobId()) return;
    if (!response.ok) throw new Error(data.detail || "examples unavailable");
    host.innerHTML = "";
    const label = document.createElement("span");
    label.textContent = data.reference ? `Try (${data.reference}):` : "Try:";
    host.appendChild(label);
    (data.examples || []).forEach((question) => {
      const button = document.createElement("button");
      button.type = "button";
      button.className = "ghost-btn chat-example";
      button.textContent = question;
      button.addEventListener("click", () => {
        box.value = question;
        askChat();
      });
      host.appendChild(button);
    });
    if (box && data.placeholder) box.placeholder = data.placeholder;
  } catch (err) {
    console.warn("chat examples unavailable:", err);
  }
}

/* Empty every panel the previous answer wrote.
 *
 * The old code cleared the answer text and the table but left the figure and
 * the follow-up buttons standing. A new question therefore showed the previous
 * question's plot for as long as the server took to reply, and the two read as
 * one answer. Plotly holds its own state on the node, so purging it is what
 * actually removes the figure; emptying `innerHTML` alone leaves the chart
 * registered and the next `newPlot` inherits its layout. */
function releaseChatVisualization() {
  const correlationPlot = document.getElementById("chat-correlation-plot");
  if (correlationPlot) Plotly.purge(correlationPlot);
  if (chatNetworkCy) {
    try {chatNetworkCy.destroy();} catch (_) {}
    chatNetworkCy = null;
  }
  releaseVisualizationResources("chat", document.getElementById("chat-plot"));
}

function clearChatOutput(preservePending = false) {
  if (!preservePending) chatPendingRequest = null;
  chatRequest += 1;
  chatPlotRequest += 1;
  chatController?.abort();
  chatController = null;
  document.getElementById("chat-ai-summary")?.removeAttribute("aria-busy");
  ensureBiologySummaryButton();
  releaseChatVisualization();
  chatResultState = null;
  document.getElementById("chat-result-controls")?.classList.add("hidden");
  chatLastResult = null;
  ["chat-answer", "chat-table", "chat-plot", "chat-followups"].forEach((id) => {
    const host = document.getElementById(id);
    if (host) host.innerHTML = "";
  });
  const plot = document.getElementById("chat-plot");
  if (plot) plot.classList.add("hidden");
  const table = document.getElementById("chat-table");
  if (table) table.classList.add("hidden");
  const views = document.getElementById("chat-views");
  if (views) views.classList.add("hidden");
  const status = document.getElementById("chat-status");
  if (status) status.textContent = chatPendingRequest && chatPendingRequest.jobId === getResultsJobId()
    && chatPendingRequest.session === jobSessionGeneration ? "Loading the dataset before answering…" : "";
}

async function askChat() {
  const question = String(document.getElementById("chat-question").value || "").trim();
  const jobIdField = document.getElementById("results-job-id");
  const jobId = jobIdField ? jobIdField.value.trim() : "";
  const status = document.getElementById("chat-status");
  if (!question) return;
  // A saved job can clear its initial Explore cache while it restores. Keep
  // this explicit user question pending until that restore has completed.
  const pending = {jobId, session:jobSessionGeneration};
  chatPendingRequest = pending;
  if (jobId && currentJobStatus === "completed" && !areExploreResultsReady(jobId)) {
    clearChatOutput(true);
    status.textContent = "Loading the dataset before answering…";
    try {
      let ready = false;
      for (let attempt = 0; attempt < 3 && !ready; attempt++) {
        ready = await ensureExploreResultsReady(jobId);
        if (chatPendingRequest !== pending || pending.session !== jobSessionGeneration || jobId !== getResultsJobId()) return;
      }
      if (!ready) throw new Error("Dataset loading did not finish. Please retry your question.");
    } catch (error) {
      if (chatPendingRequest === pending) status.textContent = error.message;
      return;
    }
  }
  if (chatPendingRequest !== pending) return;
  chatPendingRequest = null;
  // Clear before the request, not after it, so the old figure goes at the click
  // rather than when the answer arrives.
  clearChatOutput();
  if (!jobId) { status.textContent = "Load a dataset first."; return; }
  const request = chatRequest;
  let generation = explorePayloadCache.generation;
  const controller = new AbortController();
  chatController = controller;
  const isCurrent = () => request === chatRequest && generation === explorePayloadCache.generation && jobId === getResultsJobId();
  status.textContent = "Loading dataset annotations…";
  await ensureFeatureAnnotations(jobId);
  if (request !== chatRequest || jobId !== getResultsJobId()) return;
  generation = explorePayloadCache.generation;
  status.textContent = "Working...";
  try {
    const response = await fetch(apiPath(`/api/jobs/${jobId}/chat`), {
      method: "POST",
      signal: controller.signal,
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ question, stream: true }),
    });
    let data;
    if ((response.headers.get("content-type") || "").includes("application/x-ndjson")) {
      const reader = response.body.getReader(), decoder = new TextDecoder();
      let pending = "";
      const receive = line => {
        if (!line.trim() || !isCurrent()) return;
        const event = JSON.parse(line);
        if (event.type === "progress") status.textContent = event.message;
        if (event.type === "result") data = event.result;
      };
      while (true) {
        const {value, done} = await reader.read();
        pending += decoder.decode(value || new Uint8Array(), {stream: !done});
        const lines = pending.split("\n"); pending = lines.pop();
        lines.forEach(receive);
        if (done) { receive(pending); break; }
      }
      if (!data) throw new Error("The data assistant disconnected before returning an answer. Please retry.");
    } else data = await response.json();
    if (!isCurrent()) return;
    if (!response.ok) throw new Error(data.detail || `chat failed (${response.status})`);
    chatLastResult = data;
    renderChatAnswer(data);
    if (isCurrent()) status.textContent = "";
  } catch (err) {
    if (!isCurrent()) return;
    status.textContent = err.message;
  } finally {
    if (chatController === controller) chatController = null;
  }
}

// Chat answers carry labels read out of the uploaded file, so every value below
// is escaped before it reaches innerHTML. Mirrors esc() in integrated.js.
function escapeHtml(value) {
  return String(value == null ? "" : value)
    .replace(/[&<>"']/g, c => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"}[c]));
}

function renderChatAnswer(data) {
  if (["drug_match_choices","drug_match_pending","drug_match"].includes(data.kind)) { renderDrugChat(data); return; }
  const reading = data.reading || {};
  const bits = [];
  if (reading.cell_state) bits.push(`cell state <b>${escapeHtml(reading.cell_state)}</b>`);
  if (reading.cell_state_2) bits.push(`and <b>${escapeHtml(reading.cell_state_2)}</b>`);
  if (reading.contrast) bits.push(`comparison <b>${escapeHtml(reading.contrast)}</b>`);
  if ((reading.genes || []).length) bits.push(`genes <b>${escapeHtml(reading.genes.join(", "))}</b>`);
  document.getElementById("chat-answer").innerHTML =
    `<p>${escapeHtml(data.answer || "")}</p><p class="panel-copy">Read as <b>${escapeHtml(data.intent)}</b>`
    + (bits.length ? `, ${bits.join(", ")}.` : ".") + "</p>";
  if (data.caption) {
    const caption = document.createElement("p"); caption.className = "panel-copy";
    caption.textContent = data.caption; document.getElementById("chat-answer").appendChild(caption);
  }
  if (data.table_display_truncated) {
    const note = document.createElement("p"); note.className = "panel-copy";
    note.textContent = `Showing 5,000 of ${data.table_total_rows} retrieved rows. Calculations use the complete selection.`;
    document.getElementById("chat-answer").appendChild(note);
  }

  // Follow-up questions: each is answerable by this dataset, so a click never
  // lands on a protocol with no recipe.
  const followHost = document.getElementById("chat-followups");
  if (followHost) {
    followHost.innerHTML = "";
    (data.follow_ups || []).forEach((question, index) => {
      if (index === 0) {
        const label = document.createElement("span");
        label.textContent = "Next:";
        followHost.appendChild(label);
      }
      const button = document.createElement("button");
      button.type = "button";
      button.className = "ghost-btn chat-example";
      button.textContent = question;
      button.addEventListener("click", () => {
        document.getElementById("chat-question").value = question;
        askChat();
      });
      followHost.appendChild(button);
    });
  }

  const table = data.table;
  const views = document.getElementById("chat-views");
  const hasTable = Boolean(table && (table.rows || []).length);
  if (!hasTable && !data.plot) { views.classList.add("hidden"); return; }
  views.classList.remove("hidden");
  if (hasTable) initChatResultControls(data);
  else {
    chatResultState = null;
    document.getElementById("chat-result-controls")?.classList.add("hidden");
  }
  views.querySelectorAll("button").forEach(b => b.classList.toggle("hidden", b.dataset.view === "table" && !hasTable));
  document.getElementById("chat-table").classList.toggle("hidden", !hasTable);
  document.getElementById("chat-plot").classList.add("hidden");
  views.querySelectorAll("button").forEach((b, i) => b.classList.toggle("active", i === 0));
  if (["cross_modal", "modality_markers", "agent_figure", "agent_svg", "existing_view"].includes(data.plot?.kind) || (!hasTable && data.plot)) {
    document.getElementById("chat-table").classList.add("hidden");
    document.getElementById("chat-plot").classList.remove("hidden");
    views.querySelectorAll("button").forEach(b => b.classList.toggle("active", b.dataset.view === "plot"));
    drawChatPlot().catch(err => {
      document.getElementById("chat-plot").textContent = `Unable to display this figure: ${err.message}`;
    });
  }
}

// One result set drives the table and correlation plots; filters never discard it.
let chatResultState = null;
function chatResultRows() {
  const columns = chatLastResult?.table?.columns || [];
  return (chatLastResult?.table?.rows || []).map(row => Array.isArray(row)
    ? Object.fromEntries(columns.map((key, i) => [key, row[i]])) : row);
}
function filteredChatRows() {
  const state = chatResultState;
  if (!state) return chatResultRows();
  const query = state.search.trim().toLocaleLowerCase();
  const rows = chatResultRows().filter(row => {
    if (query && ![...Object.values(row), featureDisplayName(row.feature || row.gene || "", row.modality)].some(v => String(v ?? "").toLocaleLowerCase().includes(query))) return false;
    if ((state.requiredModalities || []).some(m => !(row[m] > 0))) return false;
    if (!state.correlation) return true;
    const rho = row.rho;
    if (!Number.isFinite(rho)) return false;
    if (state.relationship === "positive" && rho <= 0) return false;
    if (state.relationship === "negative" && rho >= 0) return false;
    if (state.relationship === "near_zero" && Math.abs(rho) > state.threshold) return false;
    return (state.min === "" || rho >= Number(state.min)) && (state.max === "" || rho <= Number(state.max));
  });
  const direction = state.direction === "desc" ? -1 : 1;
  if (state.sort) rows.sort((a, b) => {
    const x = a[state.sort], y = b[state.sort];
    if (x == null) return y == null ? 0 : 1;
    if (y == null) return -1;
    return direction * (typeof x === "number" && typeof y === "number"
      ? x - y : String(x).localeCompare(String(y), undefined, {numeric: true}));
  });
  return rows;
}
function filteredChatPairs() {
  const pairs = chatLastResult?.plot?.pairs || [];
  const lookup = new Map(pairs.map(pair => [JSON.stringify([pair.feature, pair.gene]), pair]));
  return filteredChatRows().map(row => lookup.get(JSON.stringify([row.feature, row.gene]))).filter(Boolean);
}
function initChatResultControls(data) {
  const host = document.getElementById("chat-result-controls");
  const defaults = data.result_controls || {};
  const columns = data.table.columns || Object.keys(data.table.rows[0] || {});
  chatResultState = {search:"", sort:defaults.sort_by || "", direction:defaults.sort_direction || "asc",
    limit:data.plot?.kind === "cross_pathways" ? 25 : 50, page:0, requiredModalities:[], relationship:defaults.relationship || "all", threshold:defaults.near_zero_threshold ?? .2,
    min:"", max:"", correlation:data.plot?.kind === "cross_modal", selectedPair:null};
  host.replaceChildren();
  host.classList.remove("hidden");
  const field = (text, control, id) => {
    const label = document.createElement("label");
    label.className = "chat-result-field";
    const caption = document.createElement("span"); caption.textContent = text;
    control.id = id; label.append(caption, control); host.appendChild(label); return control;
  };
  const input = (label, id, key, type="text") => {
    const el = document.createElement("input"); el.type = type; el.value = chatResultState[key];
    if (type === "number") { el.min = key === "threshold" ? "0" : "-1"; el.max = "1"; el.step = "any"; }
    field(label, el, id);
    el.addEventListener("input", () => {
      if (!el.checkValidity() || (key === "threshold" && el.value === "")) return;
      chatResultState[key] = key === "threshold" ? Number(el.value) : el.value;
      chatResultState.page = 0; refreshChatResults();
    });
    return el;
  };
  const select = (label, id, key, choices) => {
    const el = document.createElement("select");
    choices.forEach(([value, text]) => { const o=document.createElement("option"); o.value=value; o.textContent=text; el.appendChild(o); });
    el.value = String(chatResultState[key]); field(label, el, id);
    el.addEventListener("change", () => {
      chatResultState[key] = key === "limit" ? Number(el.value) : el.value;
      if (key === "relationship" && el.value === "near_zero") {
        chatResultState.sort="abs_rho"; chatResultState.direction="asc";
      }
      chatResultState.page=0; refreshChatResults();
    });
    return el;
  };
  input("Search results", "chat-results-search", "search", "search");
  if (data.plot?.kind === "cross_pathways") {
    const group=document.createElement("fieldset");group.className="chat-modality-filters";
    const legend=document.createElement("legend");legend.textContent="Require a hit in every checked modality";group.appendChild(legend);
    data.plot.modalities.forEach(mod=>{
      const label=document.createElement("label"),box=document.createElement("input");box.type="checkbox";box.value=mod.id;
      box.dataset.modality=mod.id; label.append(box, document.createTextNode(mod.label));group.appendChild(label);
      box.addEventListener("change",()=>{chatResultState.requiredModalities=[...group.querySelectorAll("input:checked")].map(e=>e.value);chatResultState.page=0;refreshChatResults();});
    });host.appendChild(group);
    const pdf=document.createElement("button");pdf.type="button";pdf.className="ghost-btn";pdf.id="chat-pathways-pdf";pdf.textContent="Download PDF";
    pdf.addEventListener("click",async()=>{
      try {
        document.getElementById("chat-table").classList.add("hidden");document.getElementById("chat-plot").classList.remove("hidden");
        document.querySelectorAll("#chat-views button").forEach(b=>b.classList.toggle("active",b.dataset.view === "plot"));
        await drawChatPlot();
        await exportPlotlyElementToVectorPdf("chat-plot",buildPdfFilename([getResultsJobId(),data.plot.cell_state,"cross_modality_pathways"]));
      } catch(error) {showDownloadError(error);}
    });host.appendChild(pdf);
  }
  if (chatResultState.correlation) {
    select("Relationship", "chat-results-relationship", "relationship", [["all","All pairs"],["positive","Positive ρ"],["negative","Negative ρ"],["near_zero","Near zero"]]);
    input("Near zero: |ρ| ≤", "chat-results-threshold", "threshold", "number").disabled = chatResultState.relationship !== "near_zero";
    input("Minimum ρ", "chat-results-min", "min", "number");
    input("Maximum ρ", "chat-results-max", "max", "number");
  }
  select("Sort by", "chat-results-sort", "sort", [["","Returned order"], ...columns.map(c=>[c, c === "abs_rho" ? "|ρ| (correlation strength)" : (data.column_labels?.[c] || c)])]);
  select("Order", "chat-results-direction", "direction", [["asc","Ascending"],["desc","Descending"]]);
  select("Rows per page", "chat-results-limit", "limit", [25,50,100,200,500,1000,2000,0].map(n=>[String(n),n ? String(n) : "All"]));
  const pagination=document.createElement("div"); pagination.className="chat-result-pages";
  for (const [id,label,step] of [["prev","Previous",-1],["next","Next",1]]) {
    const button=document.createElement("button"); button.type="button"; button.className="ghost-btn";
    button.id=`chat-results-${id}`; button.textContent=label;
    button.addEventListener("click",()=>{chatResultState.page+=step; refreshChatResults();});
    pagination.appendChild(button);
  }
  const count=document.createElement("span"); count.id="chat-results-count"; count.setAttribute("aria-live","polite");
  pagination.appendChild(count);host.appendChild(pagination);
  renderChatResultTable();
}
function refreshChatResults() {
  document.getElementById("chat-results-sort").value=chatResultState.sort;
  document.getElementById("chat-results-direction").value=chatResultState.direction;
  const threshold=document.getElementById("chat-results-threshold");
  if (threshold) threshold.disabled=chatResultState.relationship !== "near_zero";
  renderChatResultTable();
  if ((chatLastResult?.plot?.filterable || chatResultState.correlation || ["modality_markers","cross_pathways"].includes(chatLastResult?.plot?.kind)) && !document.getElementById("chat-plot").classList.contains("hidden")) drawChatPlot();
}
function renderChatResultTable() {
  const host=document.getElementById("chat-table"), state=chatResultState;
  const rows=filteredChatRows(), columns=chatLastResult.table.columns || Object.keys(rows[0] || {});
  const limit=state.limit || Math.max(rows.length,1);
  state.page=Math.max(0,Math.min(state.page,Math.ceil(rows.length/limit)-1));
  const start=state.page*limit, end=Math.min(start+limit,rows.length);
  document.getElementById("chat-results-prev").disabled=state.page === 0;
  document.getElementById("chat-results-next").disabled=end >= rows.length;
  document.getElementById("chat-results-count").textContent=`${rows.length ? start+1 : 0}–${end} of ${rows.length} matching / ${chatResultRows().length} returned results`;
  host.replaceChildren();
  const table=document.createElement("table"), head=document.createElement("thead"), tr=document.createElement("tr"), body=document.createElement("tbody");
  columns.forEach(key=>{
    const th=document.createElement("th"), button=document.createElement("button");
    const active=state.sort === key;
    th.setAttribute("aria-sort",active ? (state.direction === "asc" ? "ascending" : "descending") : "none");
    button.type="button"; button.className="chat-sort-button";
    button.textContent=(key === "abs_rho" ? "|ρ|" : (chatLastResult.column_labels?.[key] || key))+(active ? (state.direction === "asc" ? " ↑" : " ↓") : " ↕");
    button.addEventListener("click",()=>{state.direction=active && state.direction === "asc" ? "desc" : "asc";state.sort=key;state.page=0;refreshChatResults();});
    th.appendChild(button);tr.appendChild(th);
  });
  head.appendChild(tr);
  rows.slice(start,end).forEach(row=>{
    const tr=document.createElement("tr");
    columns.forEach(key=>{const td=document.createElement("td");td.textContent=["rho","abs_rho"].includes(key) && Number.isFinite(row[key]) ? row[key].toFixed(5) : formatChatCell(row[key]);td.title=String(row[key] ?? "");if (["feature","gene"].includes(key) && featureAnnotation(row[key], row.modality)) { td.textContent=featureDisplayName(row[key], row.modality); const info=featureAnnotation(row[key],row.modality); td.title=`${info.status} · ${info.source} · ${info.source_cell}`; }if (key === "pathway" && chatLastResult.plot?.kind === "cross_pathways") {
      const button=document.createElement("button");button.type="button";button.className="ghost-btn";button.textContent=row.pathway;
      button.title=`Open ${row.id} in ${chatLastResult.plot.source === "marker" ? "Explore" : "Differential"}`;
      button.addEventListener("click",()=>openCrossPathway(row,chatLastResult.plot));td.replaceChildren(button);
    } else if (row.hits?.[key]) td.title=row.hits[key].join("\n");
    tr.appendChild(td);});
    if (state.correlation) {
      const td=document.createElement("td"), button=document.createElement("button");button.type="button";button.className="ghost-btn";button.textContent="Plot";
      button.setAttribute("aria-label",`Plot ${row.feature} / ${row.gene}`);
      button.addEventListener("click",()=>{state.selectedPair=JSON.stringify([row.feature,row.gene]);document.querySelector('#chat-views [data-view="plot"]').click();});
      td.appendChild(button);tr.appendChild(td);
    }
    body.appendChild(tr);
  });
  if (state.correlation) {const th=document.createElement("th");th.textContent="View";tr.appendChild(th);}
  table.append(head,body);host.appendChild(table);
  if (!rows.length) {const message=document.createElement("p");message.textContent="No results match these filters. Change the search or selected filters.";host.appendChild(message);}
}

function formatChatCell(value) {
  if (value === null || value === undefined) return "";
  if (typeof value === "number") {
    if (value !== 0 && Math.abs(value) < 0.001) return value.toExponential(2);
    return String(Math.round(value * 1000) / 1000);
  }
  return String(value);
}

/* The plot view reuses the DotPlot the Explore tab draws, so a chat answer can
 * never introduce a figure the rest of the tool does not produce. */

/* DotPlot: one dot per (gene, cell state). Colour is the mean of the expression
 * layer, size is the fraction of cells in which the gene is detected. Cell
 * states run in the dataset's canonical order, the centroid ordering, so this
 * figure reads the same way as every other plot in the tool. */
function renderDotPlotFigure(hostId, payload) {
  const genes = payload.genes || [];
  const states = payload.states || [];
  const mean = payload.mean || [];
  const frac = payload.frac || [];
  const host = document.getElementById(hostId);
  if (!host) return;
  if (!genes.length || !states.length || (payload.state_n && !payload.state_n.some(n => n > 0))) {
    try { Plotly.purge(hostId); } catch (err) { /* no previous plot */ }
    host.innerHTML = "<span class=\"warn\">No observations match the selected genes and filters.</span>";
    return;
  }
  // scALABLE writes plain HTML into this div for its status messages. Plotly
  // still believes it owns the container after that, and the redraw comes back
  // blank, so the container is released first.
  try { Plotly.purge(hostId); } catch (err) { /* nothing drawn there yet */ }
  let maxMean = 0, minMean = 0;
  mean.forEach((row) => row.forEach((v) => { if (v > maxMean) maxMean = v; if (v < minMean) minMean = v; }));
  const x = [], y = [], size = [], color = [], text = [];
  genes.forEach((gene, gi) => {
    states.forEach((state, si) => {
      if (payload.state_n && !payload.state_n[si]) return;
      x.push(si);
      y.push(gi);
      const f = (frac[gi] || [])[si] || 0;
      const m = (mean[gi] || [])[si] || 0;
      size.push(4 + f * 18);
      color.push(m);
      text.push(`${featureHover(gene, payload.modality)}<br>${state}<br>mean ${m.toFixed(3)}<br>values > 0: ${(f * 100).toFixed(0)}%`);
    });
  });
  host.style.overflowX = "auto";
  const plotWidth = Math.max(host.clientWidth || 500, 440 + 28 * states.length);
  Plotly.react(hostId, [{
    type: "scatter", mode: "markers", x, y, text, hoverinfo: "text",
    marker: {
      size, color,
      // White at no expression through to red at the highest mean, so an
      // unexpressed gene reads as absent rather than as a pale colour.
      colorscale: [[0, "#FFFFFF"], [0.5, "#F4A582"], [1, "#B2182B"]],
      cmin: minMean, cmax: maxMean > minMean ? maxMean : minMean + 1,
      colorbar: { title: { text: "mean", side: "right" }, thickness: 10 },
      line: { width: 0 },
    },
  }], {
    width: plotWidth,
    autosize: false,
    margin: { l: genes.some(g => featureAnnotation(g, payload.modality)) ? 370 : 180, r: 50, t: 10, b: 180 },
    xaxis: {
      tickvals: states.map((_, i) => i), ticktext: states,
      tickangle: -90, tickfont: { size: 9 }, showgrid: false,
      range: [-0.6, states.length - 0.4],
    },
    yaxis: {
      tickvals: genes.map((_, i) => i), ticktext: genes.map(g => featureDisplayName(g, payload.modality)),
      tickfont: { size: 10 }, showgrid: false, range: [-0.6, genes.length - 0.4],
    },
    height: Math.max(240, 22 * genes.length + 170),
  }, { responsive: true, displaylogo: false });
}

/* CombPlot shows individual observations by default; donor means are optional.
 * State names label the top colour strip. Column details belong only in hover.
 * Explicit subplot domains keep each gene and annotation band on its own row. */
function combGeneTraces(gene, values, colors, hover, axis, modality) {
  const common = {xaxis: "x", yaxis: axis, showlegend: false,
    hovertemplate: `${featureHover(gene, modality)}<br>%{text}<br>%{y}<extra></extra>`};
  // A zero has no visible bar area. Retain its individual hover point on one
  // transparent SVG line, rather than allocating a zero-height SVG rectangle
  // per observation. Positive and negative bars retain their original positions,
  // widths, values and colors. Both traces remain vector objects in PDF export.
  const bars = [], zeros = [];
  values.forEach((value, i) => (value === 0 ? zeros : bars).push(i));
  const traces = [{...common, type: "bar", x: bars, y: bars.map(i => values[i]), width: 1,
    marker: {color: bars.map(i => colors[i]), line: {width: 0}},
    text: bars.map(i => hover[i]), textposition: "none"}];
  if (zeros.length) traces.push({...common, type: "scatter", mode: "lines",
    x: zeros, y: zeros.map(() => 0), text: zeros.map(i => hover[i]),
    line: {color: "rgba(0,0,0,0)", width: 0, simplify: true}});
  return traces;
}

function renderCombPlotFigure(hostId, payload) {
  const genes = payload.genes || [];
  const columns = payload.columns || [];
  const values = payload.values || [];
  const colors = payload.colors || [];
  const columnUnit = payload.unit === "cells" ? (payload.observation_unit || "cells") : "donor groups";
  const groupLabel = payload.group_label || "cell state";
  const host = document.getElementById(hostId);
  if (!host) return;
  if (!genes.length || !columns.length) {
    host.innerHTML = "<span class=\"warn\">No observations match the selected filters.</span>";
    return;
  }

  try { Plotly.purge(hostId); } catch (err) { /* nothing drawn there yet */ }
  const nCols = columns.length;
  const x = columns.map((_, i) => i);
  const hover = columns.map((c) =>
    payload.unit === "cells"
      ? `${c.cell}<br>${c.group}${c.donor ? `<br>${c.donor}` : ""}`
      : `${c.donor}<br>${c.group}<br>${c.n_cells} cells`);

  // Where each group's block of donors starts and ends, for the strip and ticks.
  const firstAt = new Map(), lastAt = new Map();
  columns.forEach((c, i) => {
    if (!firstAt.has(c.group)) firstAt.set(c.group, i);
    lastAt.set(c.group, i);
  });
  const blocks = [];
  firstAt.forEach((from, group) => {
    const to = lastAt.get(group);
    blocks.push({ group, center: (from + to) / 2, span: to - from + 1 });
  });
  blocks.sort((a, b) => a.center - b.center);

  /* The annotation bands under the gene rows: one band per covariate LEVEL,
   * with a mark on every column that carries that level. The server sends one
   * value per column per covariate, so a level with no column draws no band. */
  const trackTable = payload.tracks || {};
  const trackLevels = payload.track_levels || {};
  const trackNames = payload.track_names || Object.keys(trackTable);
  const trackRows = [];
  trackNames.forEach((name) => {
    const perColumn = trackTable[name] || [];
    if (perColumn.length !== nCols) return;
    const levels = trackLevels[name] || Array.from(new Set(perColumn));
    levels.forEach((level) => {
      const at = [];
      for (let i = 0; i < nCols; i += 1) if (perColumn[i] === level) at.push(i);
      if (at.length) {
        trackRows.push({ name, level, at, label: `${name}: ${level === "" ? "unrecorded" : level}` });
      }
    });
  });

  /* Left margin has to hold the longest band label, which is longer than any
   * gene name. Measured from the character count rather than guessed, so a
   * bundle with longer level names still fits. */
  const labelChars = trackRows.reduce((m, r) => Math.max(m, r.label.length), 0);
  const marginL = Math.min(190, Math.max(84, Math.round(labelChars * 4.7) + 40));
  const marginR = 14;

  /* Which state names get a label. With 39 states over one panel the -45 degree
   * labels collide wherever a state holds few donors, so labels are placed
   * widest-block-first and a name is skipped when its block centre falls within
   * MIN_LABEL_PX of a name already placed. Wide blocks therefore keep their
   * label and narrow ones lose it; every column still names its state on hover,
   * both on the colour strip and on every bar. */
  const plotW = Math.max(240, (host.clientWidth || 1000) - marginL - marginR);
  const pxPerColumn = plotW / Math.max(1, nCols);
  const MIN_LABEL_PX = 16;
  const centrePx = blocks.map((b) => (b.center + 0.5) * pxPerColumn);
  const byWidth = blocks.map((_, i) => i)
    .sort((a, b) => (blocks[b].span - blocks[a].span) || (a - b));
  const placed = [];
  byWidth.forEach((i) => {
    if (placed.every((j) => Math.abs(centrePx[i] - centrePx[j]) >= MIN_LABEL_PX)) placed.push(i);
  });
  placed.sort((a, b) => a - b);
  const tickvals = placed.map((i) => blocks[i].center);
  const ticktext = placed.map((i) => blocks[i].group);

  /* Vertical budget in pixels, converted to axis domains, so a row keeps the
   * same height whatever the gene count. Top to bottom: the colour strip, one
   * row per gene, then the annotation bands. */
  const STRIP_PX = 16, GENE_PX = 88, GAP_PX = 10, TRACK_PX = 11;
  const bodyPx = STRIP_PX + genes.length * GENE_PX + trackRows.length * TRACK_PX
    + GAP_PX * (genes.length + (trackRows.length ? 1 : 0));
  /* The top margin is exactly the height the rotated labels need. The figure
   * used a fixed 96 px, which left the names floating over empty space. */
  const longest = ticktext.reduce((m, t) => Math.max(m, t.length), 0);
  const marginT = Math.min(150, Math.max(16, Math.round(longest * 5.4 * 0.7071) + 8));
  const marginB = 42;

  const frac = (px) => px / bodyPx;
  const traces = [];
  const layout = {
    showlegend: false, bargap: 0, hovermode: "closest",
    margin: { l: marginL, r: marginR, t: marginT, b: marginB },
    height: Math.round(bodyPx + marginT + marginB),
  };

  /* The colour strip: one cell per column, coloured by its group. It sits on
   * yaxis, a name Plotly accepts. The earlier code called it "ystrip", which is
   * not a legal axis id, so the strip fell back onto the default axis and the
   * label axis anchored to nothing. */
  let top = 1;
  // The strip is one rectangle per group block, not per column: a run of the
  // same colour is a single mark. 1324 bars become 24 on this dataset.
  const sx = [], sw = [], scolor = [], stext = [];
  let blockFrom = 0;
  columns.forEach((c, i) => {
    if (i === columns.length - 1 || columns[i + 1].group !== c.group) {
      const span = i - blockFrom + 1;
      sx.push((blockFrom + i) / 2);
      sw.push(span);
      scolor.push(colors[blockFrom]);
      stext.push(`${c.group}<br>${span} ${columnUnit}`);
      blockFrom = i + 1;
    }
  });
  traces.push({
    type: "bar", x: sx, y: sx.map(() => 1), width: sw,
    marker: { color: scolor, line: { width: 0 } },
    hovertext: stext, textposition: "none", hoverinfo: "text",
    xaxis: "x", yaxis: "y",
  });
  layout.yaxis = {
    domain: [top - frac(STRIP_PX), top], range: [0, 1], autorange: false,
    showticklabels: false, showgrid: false, zeroline: false, fixedrange: true,
  };
  top -= frac(STRIP_PX);

  // The state names, on their own axis anchored to the top of the strip, so
  // they sit against the colours they annotate.
  layout.xaxis2 = {
    overlaying: "x", side: "top", anchor: "y",
    tickvals, ticktext, tickangle: -45, tickfont: { size: 9 },
    showgrid: false, zeroline: false, showline: false, ticks: "",
    range: [-0.5, nCols - 0.5], fixedrange: true,
  };
  traces.push({
    type: "scatter", mode: "markers", x: tickvals, y: tickvals.map(() => 1),
    marker: { opacity: 0 }, hoverinfo: "skip",
    xaxis: "x2", yaxis: "y", showlegend: false,
  });

  genes.forEach((gene, gi) => {
    top -= frac(GAP_PX);
    const axis = `y${gi + 2}`;
    if (nCols > 2000) {
      traces.push(...combGeneTraces(gene, values[gi], colors, hover, axis, payload.modality));
    } else {
      traces.push({
        type: "bar", x, y: values[gi], width: 1,
        marker: { color: colors, line: { width: 0 } },
        hovertext: hover.map(value => `${featureHover(gene, payload.modality)}<br>${value}`), textposition: "none", hoverinfo: "text+y",
        xaxis: "x", yaxis: axis,
      });
    }
    layout[`yaxis${gi + 2}`] = {
      domain: [Math.max(0, top - frac(GENE_PX)), top],
      title: { text: gene, font: { size: 11 } },
      rangemode: "tozero", zeroline: true, showgrid: false,
      tickfont: { size: 9 },
    };
    top -= frac(GENE_PX);
  });

  /* One band per level, drawn as bars rather than a heatmap: a Plotly heatmap
   * exports as a raster image, and these figures have to stay vector. Every
   * mark is a rectangle in the SVG. */
  const trackAxis = `y${genes.length + 2}`;
  if (trackRows.length) {
    top -= frac(GAP_PX);
    // One bar per contiguous run, not one per column. On this dataset the
    // covariate marks fall from 5,296 to 611, 88.5% fewer, because a level
    // almost always occupies a stretch of neighbouring donors. The figure is
    // identical; only the number of SVG rectangles changes.
    const tx = [], ty = [], tbase = [], ttext = [], twidth = [];
    trackRows.forEach((row, k) => {
      const floorAt = trackRows.length - 1 - k;   // first covariate on top
      let runStart = null, previous = null;
      const flush = () => {
        if (runStart === null) return;
        const span = previous - runStart + 1;
        tx.push((runStart + previous) / 2);
        ty.push(0.82);
        tbase.push(floorAt + 0.09);
        twidth.push(span);
        ttext.push(`${row.label}<br>${span} ${columnUnit}`);
        runStart = null;
      };
      row.at.forEach((i) => {
        if (previous !== null && i === previous + 1) { previous = i; return; }
        flush();
        runStart = i;
        previous = i;
      });
      flush();
    });
    traces.push({
      type: "bar", x: tx, y: ty, base: tbase, width: twidth,
      marker: { color: "#2B2B2B", line: { width: 0 } },
      hovertext: ttext, textposition: "none", hoverinfo: "text",
      xaxis: "x", yaxis: trackAxis,
    });
    layout[`yaxis${genes.length + 2}`] = {
      domain: [Math.max(0, top - frac(trackRows.length * TRACK_PX)), top],
      range: [0, trackRows.length], autorange: false,
      tickvals: trackRows.map((_, k) => trackRows.length - 1 - k + 0.5),
      ticktext: trackRows.map((r) => r.label),
      tickfont: { size: 8 }, ticks: "", showgrid: false, zeroline: false,
      fixedrange: true,
    };
  }

  const dropped = blocks.length - placed.length;
  const note = dropped > 0
    ? `; ${dropped} of ${blocks.length} state names hidden where blocks are too narrow to label`
    : "";
  layout.xaxis = {
    domain: [0, 1], anchor: trackRows.length ? trackAxis : `y${genes.length + 1}`,
    showticklabels: false, showgrid: false,
    zeroline: false, range: [-0.5, nCols - 0.5], fixedrange: true,
    title: { text: `${nCols} ${columnUnit}, ordered by ${groupLabel}${note}`,
             font: { size: 10 } },
  };
  Plotly.react(hostId, traces, layout, { responsive: true, displaylogo: false });
}

/* Group-by and level filtering for the DotPlot and CombPlot.
 *
 * The variables offered come from /plot-variables, which lists only the
 * categorical columns with a workable number of levels. The whole obs table
 * would include per-cell numerics such as n_counts, and grouping by one of
 * those would draw a column per cell.
 */
let plotVariablesCache = null;

// Cell states that carry replicate profiles, i.e. the states the released object holds.
// loadPlotVariables reports them as the cluster variable's values.
let replicateStates = null;

async function loadPlotVariables(jobId) {
  if (plotVariablesCache && plotVariablesCache.jobId === jobId) return plotVariablesCache;
  // apiPath honours CELLHARMONY_ROOT_PATH; a bare path 404s wherever the app
  // is mounted under a prefix, which is how the Group by list stayed empty.
  const generation = explorePayloadCache.generation;
  const data = await exploreMetadataCache.fetch(apiPath(`/api/jobs/${jobId}/plot-variables`));
  if (generation !== explorePayloadCache.generation || jobId !== getResultsJobId()) throw new Error("Visualization changed.");
  plotVariablesCache = { jobId, ...data };
  const clusterVariable = (data.variables || []).find(
    (variable) => String(variable.field) === String(data.cluster_key));
  if (clusterVariable && Array.isArray(clusterVariable.values)) {
    replicateStates = new Set(clusterVariable.values.map(String));
  }
  return plotVariablesCache;
}

async function refreshGroupControls(panelKey) {
  const jobField = document.getElementById("results-job-id");
  const jobId = jobField ? jobField.value.trim() : "";
  const groupBy = document.getElementById(panelElementId(panelKey, "groupby"));
  const groups = document.getElementById(panelElementId(panelKey, "groups"));
  if (!jobId || !groupBy || !groups) return;
  const generation = explorePayloadCache.generation;
  const metadataKey = `${generation}|${jobId}`;
  const isCurrent = () => generation === explorePayloadCache.generation && jobId === getResultsJobId();
  if (groupBy.dataset.metadataKey === metadataKey) return;
  let info;
  try {
    info = await loadPlotVariables(jobId);
  } catch (err) {
    if (!isCurrent()) return;
    // Swallowing this left an empty Group by select with nothing said, so the
    // control looked broken rather than unavailable.
    console.warn("plot variables unavailable:", err);
    groupBy.innerHTML = '<option value="">unavailable</option>';
    groups.innerHTML = "";
    delete groupBy.dataset.metadataKey;
    return;
  }
  if (!isCurrent()) return;
  if (groupBy.dataset.metadataKey !== metadataKey) {
    groupBy.innerHTML = "";
    info.variables.forEach((variable) => {
      const option = document.createElement("option");
      option.value = variable.field;
      option.textContent = `${variable.field} (${variable.n})`;
      groupBy.appendChild(option);
    });
    groupBy.value = info.cluster_key;
    groupBy.onchange = () => {
      fillGroupLevels(panelKey, info);
      loadVisualizationPanel(panelKey);
    };
    groups.onchange = () => loadVisualizationPanel(panelKey);
    fillGroupLevels(panelKey, info);
    groupBy.dataset.metadataKey = metadataKey;
  }
}

/* The levels of the chosen variable. Nothing is selected to start with, which
 * the server reads as "every level", so the plot opens complete. */
function fillGroupLevels(panelKey, info) {
  const groupBy = document.getElementById(panelElementId(panelKey, "groupby"));
  const groups = document.getElementById(panelElementId(panelKey, "groups"));
  if (!groupBy || !groups) return;
  const variable = info.variables.find((v) => v.field === groupBy.value);
  groups.innerHTML = "";
  (variable ? variable.values : []).forEach((level) => {
    const option = document.createElement("option");
    option.value = level;
    option.textContent = level;
    groups.appendChild(option);
  });
}

/* The Color by and Coordinates lists for the UMAP cell-type view.
 *
 * Both come from /plot-variables, which offers the categorical obs columns with
 * a workable number of levels and every obsm entry with two or more columns. The
 * empty value is the default in each list: the cellHarmony cell-state assignment
 * and the cellHarmony projection, which is what the panel drew before.
 */
async function refreshUmapOptions(panelKey) {
  const jobId = getResultsJobId();
  const colorBy = document.getElementById(panelElementId(panelKey, "colorby"));
  const coords = document.getElementById(panelElementId(panelKey, "coords"));
  if (!jobId || !colorBy || !coords) return;
  const generation = explorePayloadCache.generation;
  const metadataKey = `${generation}|${jobId}`;
  const isCurrent = () => generation === explorePayloadCache.generation && jobId === getResultsJobId();
  if (colorBy.dataset.metadataKey === metadataKey && coords.dataset.metadataKey === metadataKey) return;
  let info;
  try {
    info = await loadPlotVariables(jobId);
  } catch (err) {
    if (!isCurrent()) return;
    // Say it rather than leaving two empty lists that look broken.
    console.warn("UMAP options unavailable:", err);
    colorBy.innerHTML = '<option value="">unavailable</option>';
    coords.innerHTML = '<option value="">unavailable</option>';
    return;
  }
  if (!isCurrent()) return;

  const previousColor = colorBy.value;
  colorBy.innerHTML = "";
  const clusterOption = document.createElement("option");
  clusterOption.value = "";
  const layerLabel = key => currentAnalysisLayers?.layers?.find(entry => entry.key === key)?.label || key;
  clusterOption.textContent = layerLabel(info.cluster_key);
  colorBy.appendChild(clusterOption);
  (info.color_variables || info.variables || []).forEach((variable) => {
    if (String(variable.field) === String(info.cluster_key)) return;
    const option = document.createElement("option");
    option.value = variable.field;
    option.textContent = `${layerLabel(variable.field)} (${variable.n})`;
    colorBy.appendChild(option);
  });
  colorBy.value = Array.from(colorBy.options).some((o) => o.value === previousColor) ? previousColor : "";
  colorBy.dataset.jobId = jobId;
  colorBy.dataset.metadataKey = metadataKey;

  const previousCoords = coords.value;
  coords.innerHTML = "";
  const coordOptions = (info.coords || []).length ? info.coords : [{ key: "", label: "cellHarmony UMAP" }];
  const numeric = info.numeric_variables || [];
  // Two numeric annotations are the minimum for a pair of axes.
  // Nathan, 2026-09-01: "Coordinates has to be 2 fields not 1". The X and Y
  // selects below ARE the coordinate control, so no meta-option is offered and
  // nothing hides them.
  const coordEntries = coordOptions;
  coordEntries.forEach((entry) => {
    const option = document.createElement("option");
    option.value = entry.key || "";
    option.textContent = entry.label || entry.key || "cellHarmony UMAP";
    coords.appendChild(option);
  });
  coords.value = Array.from(coords.options).some((o) => o.value === previousCoords) ? previousCoords : "";
  coords.dataset.jobId = jobId;
  coords.dataset.metadataKey = metadataKey;

  // The axis lists. A field shows its range and how many cells carry a value,
  // because a metadata column recorded for part of the dataset draws a panel
  // with fewer cells than the UMAP has.
  const axisSelects = [
    [document.getElementById(panelElementId(panelKey, "xfield")), 0],
    [document.getElementById(panelElementId(panelKey, "yfield")), 1],
  ];
  axisSelects.forEach(([select, defaultIndex]) => {
    if (!select) return;
    const previous = select.value;
    select.innerHTML = "";
    numeric.forEach((entry) => {
      const option = document.createElement("option");
      option.value = entry.field;
      const missing = Number(entry.n_missing) > 0 ? `, ${entry.n_missing} without a value` : "";
      option.textContent = `${entry.label || entry.field} (${formatAxisNumber(entry.min)} to ${formatAxisNumber(entry.max)}${missing})`;
      select.appendChild(option);
    });
    if (Array.from(select.options).some((o) => o.value === previous)) {
      select.value = previous;
    } else if (numeric[defaultIndex]) {
      select.value = numeric[defaultIndex].field;
    }
    select.dataset.jobId = jobId;
    if (select.dataset.wired !== "1") {
      select.dataset.wired = "1";
      select.addEventListener("change", () => loadVisualizationPanel(panelKey));
    }
  });
  applyBothUmapDefaults(panelKey, jobId, info);

  if (colorBy.dataset.wired !== "1") {
    colorBy.dataset.wired = "1";
    colorBy.addEventListener("change", () => loadVisualizationPanel(panelKey));
  }
  if (coords.dataset.wired !== "1") {
    coords.dataset.wired = "1";
    coords.addEventListener("change", () => {
      syncUmapAxisFields(panelKey);
      loadVisualizationPanel(panelKey);
    });
  }
  syncUmapAxisFields(panelKey);
}

/* The X and Y lists belong to the "obs columns" coordinate choice alone, so they
 * stay hidden while the panel draws an embedding. */
function syncUmapAxisFields(panelKey) {
  const mode = getPanelSelectValue(panelKey, "mode");
  // The X and Y lists ARE the coordinate control, so they show whenever the panel
  // draws cells. Hiding them behind a meta-option is what left Nathan looking at a
  // single "Coordinates" dropdown three times over.
  const showAxes = UMAP_COORD_MODES.has(mode);
  // The single "Coordinates" dropdown is retired: it offered one field where a
  // coordinate set needs two. It stays in the DOM because other code reads its
  // value, but the reader never sees it.
  const legacy = document.getElementById(panelElementId(panelKey, "coords-field"));
  if (legacy) legacy.classList.add("hidden");
  ["xfield-field", "yfield-field"].forEach((suffix) => {
    const field = document.getElementById(panelElementId(panelKey, suffix));
    if (field) field.classList.toggle("hidden", !showAxes);
  });
}

/* Axis ranges read as numbers a person can compare, not as 17 decimal places. */
function formatAxisNumber(value) {
  const number = Number(value);
  if (!Number.isFinite(number)) return "?";
  if (Math.abs(number) >= 1000 || (number !== 0 && Math.abs(number) < 0.01)) {
    return number.toExponential(1);
  }
  return String(Math.round(number * 100) / 100);
}

function appendGeneSetGroupParams(params, panelKey) {
  const groupBy = document.getElementById(panelElementId(panelKey, "groupby"));
  const groups = document.getElementById(panelElementId(panelKey, "groups"));
  if (groupBy && groupBy.value) params.set("group_by", groupBy.value);
  if (groups) {
    Array.from(groups.selectedOptions).forEach((option) => {
      params.append("groups", option.value);
    });
  }
}


function panelGroupParams(panelKey) {
  const groupBy = document.getElementById(panelElementId(panelKey, "groupby"));
  const groups = document.getElementById(panelElementId(panelKey, "groups"));
  const parts = [];
  if (groupBy && groupBy.value) parts.push(`group_by=${encodeURIComponent(groupBy.value)}`);
  if (groups) {
    Array.from(groups.selectedOptions).forEach((option) => {
      parts.push(`groups=${encodeURIComponent(option.value)}`);
    });
  }
  return parts.join("&");
}

/* Draw the figure for the current chat answer.
 *
 * Two defects this replaces. The container was cleared with innerHTML = "",
 * which removes the nodes but leaves Plotly believing the div is still its own,
 * so the next Plotly.react drew nothing and the panel came back blank on the
 * second visit. Plotly.purge is the supported way to release a container.
 *
 * And a differential answer asked for a volcano, which nothing here drew, so
 * that example reported "no plot" however many times it was asked.
 */
async function drawChatPlot() {
  const result = chatLastResult || {};
  const spec = result.plot;
  const host = document.getElementById("chat-plot");
  if (!host) return;

  // Release Plotly, integrated and network resources before another figure.
  releaseChatVisualization();
  host.innerHTML = "";

  if (!spec) {
    host.innerHTML = "<span class=\"warn\">This answer has no figure; the table holds the result.</span>";
    return;
  }
  const jobId = document.getElementById("results-job-id").value.trim();
  const request = ++chatPlotRequest;
  const generation = explorePayloadCache.generation;
  const isCurrent = () => request === chatPlotRequest && result === chatLastResult
    && generation === explorePayloadCache.generation && jobId === getResultsJobId();

  if (spec.kind === "agent_figure") {
    await Plotly.newPlot(host, spec.figure.data || [], spec.figure.layout || {}, {responsive:true, displaylogo:false});
    return;
  }
  if (spec.kind === "agent_svg") {
    const source = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(spec.svg);
    const image = document.createElement("img"); image.src = source;
    image.alt = spec.caption || "Diagram from retrieved dataset results";
    image.style.width = "100%"; image.style.maxHeight = "800px";
    const download = document.createElement("a"); download.href = source;
    download.download = "scalable-chat-diagram.svg"; download.textContent = "Download SVG";
    download.className = "ghost-btn"; host.append(image, download);
    return;
  }
  if (spec.kind === "existing_view") {
    if (spec.view === "dotplot") renderDotPlotFigure("chat-plot", spec.payload);
    else if (spec.view === "frequency") renderPanelUmap(null, spec.payload, "frequency", getPlotDotScale(), "chat-plot");
    else if (spec.view === "umap_states") renderPanelUmap(null, expandPlotColumns(spec.payload), "cluster", getPlotDotScale(), "chat-plot");
    else if (spec.view === "umap" || spec.view === "violin") {
      renderPanelExpression(null, spec.payload, spec.view, getPlotDotScale(), "chat-plot");
    } else if (spec.view === "combplot") {
      const params = new URLSearchParams({genes:spec.genes.join(","), modality:spec.modality, deferred:"true", unit:"cells"});
      if (spec.group_by) params.set("group_by", spec.group_by);
      const payload = await explorePayloadCache.fetch(apiPath(`/api/jobs/${jobId}/combplot?${params}`),
        message => {if (isCurrent()) host.textContent = message;});
      if (isCurrent()) renderCombPlotFigure("chat-plot", payload);
    } else if (spec.view === "volcano" || spec.view === "differential_heatmap") {
      const draw = spec.view === "volcano" ? renderDifferentialVolcano : renderDifferentialHeatmap;
      draw(spec.payload, null, {targetId:"chat-plot", modality:spec.modality});
    } else if (spec.view === "network" || spec.view === "pathway") {
      await ScalableIntegrated.mount(host, {...integratedOptions(jobId,
        spec.view === "network" ? "integrated_network" : "integrated_pathway",
        spec.cell_state, spec.modality, spec.source), contrast:spec.contrast,
        features:spec.features, id:spec.id, externalPdf:false});
    } else if (spec.view === "marker_heatmap") {
      host.textContent = "Loading the existing interactive marker heatmap…";
      const params = new URLSearchParams({modality:spec.modality, compact:"true", cells_per_sample:String(panelCellsPerSample("chat"))});
      if (spec.state_layer) params.set("state_layer", spec.state_layer);
      const url = withRootPath(`/jobs/${jobId}/marker/heatmap/viewer?${params}`);
      const response = await fetch(url, {signal:chatController?.signal});
      if (!response.ok) throw new Error(`Marker heatmap returned HTTP ${response.status}.`);
      const html = await response.text();
      if (!isCurrent()) return;
      const frame = document.createElement("iframe");
      frame.className = "morpheus-frame"; frame.title = "Interactive marker heatmap";
      frame.style.height = "650px"; frame.style.width = "100%";
      frame.referrerPolicy = "no-referrer";
      const base = document.createElement("base"); base.href = new URL(url, window.location.href).href;
      frame.srcdoc = html.replace(/<head>/i, `<head>${base.outerHTML}`);
      host.replaceChildren(frame);
    }
    return;
  }

  if (spec.kind === "cross_pathways") {
    const all=filteredChatRows(), limit=chatResultState.limit || Math.max(1,all.length);
    const rows=all.slice(chatResultState.page*limit,(chatResultState.page+1)*limit);
    if (!rows.length) {host.textContent="No pathways match the selected modality requirements.";return;}
    const traces=spec.modalities.map(mod=>({type:"bar",orientation:"h",name:mod.label,
      x:rows.map(r=>r[mod.id]), y:rows.map(r=>r.id), marker:{color:mod.color},
      customdata:rows.map(r=>[r.id,r.pathway,(r.hits[mod.id] || []).join(", ")]),
      hovertemplate:"%{customdata[1]}<br>Unique features: %{x}<br>%{customdata[2]}<extra>"+mod.label+"</extra>"}));
    await Plotly.newPlot(host,traces,{barmode:"stack",height:Math.max(380,rows.length*32+160),
      margin:{l:310,r:25,t:65,b:85},title:{text:`Cross-modality pathways: ${spec.cell_state}`,font:{size:16}},
      xaxis:{title:{text:"Unique features per pathway, counted within each modality"},rangemode:"tozero",dtick:Math.max(1,Math.ceil(Math.max(...rows.map(r=>r.total_hits))/10))},
      yaxis:{tickvals:rows.map(r=>r.id),ticktext:rows.map(r=>r.pathway),categoryorder:"array",categoryarray:rows.map(r=>r.id).reverse(),automargin:true},
      legend:{orientation:"h",y:1.12}}, {responsive:true,displaylogo:false});
    if (!isCurrent()) return;
    host.on("plotly_click",event=>{const id=event.points?.[0]?.customdata?.[0];const row=rows.find(r=>r.id===id);if(row)openCrossPathway(row,spec);});
    return;
  }

  if (spec.kind === "modality_markers") {
    const best = new Map();
    filteredChatRows().forEach(row => {
      if (!best.has(row.modality) || best.get(row.modality).marker_r < row.marker_r) best.set(row.modality, row);
    });
    const rows = [...best.values()].sort((a,b) => b.marker_r - a.marker_r);
    if (!rows.length) { host.textContent = "No markers match these filters."; return; }
    const labels = rows.map(r => `${r.modality}: ${featureDisplayName(r.feature, r.modality)}`);
    Plotly.newPlot(host, [{type:"bar", orientation:"h", x:rows.map(r=>r.marker_r), y:labels,
      marker:{color:rows.map(r=>r.annotation === "Unidentified" ? "#64748b" : "#0f807c")},
      hovertemplate:"%{y}<br>MarkerFinder Pearson r: %{x:.4f}<extra></extra>"}],
      {height:Math.max(300,rows.length*55+110), margin:{l:270,r:25,t:45,b:60},
       title:{text:`Best retained marker per modality: ${spec.cell_state}`,font:{size:15}},
       xaxis:{title:{text:"Pearson r with cell-state membership"},rangemode:"tozero"},
       yaxis:{automargin:true,categoryorder:"array",categoryarray:labels.slice().reverse()}},
      {responsive:true,displaylogo:false});
    return;
  }
  if (spec.kind === "cross_modal") {
    const pairs = filteredChatPairs();
    if (!pairs.length) { host.textContent = "No pairs match these filters. Change the relationship, search, or correlation range."; return; }
    const select = document.createElement("select");
    select.setAttribute("aria-label", "Expression correlation pair");
    pairs.forEach((pair, i) => {
      const option = document.createElement("option");
      option.value = String(i);
      option.textContent = `${pair.feature} / ${pair.gene} (Spearman ρ = ${pair.rho.toFixed(3)})`;
      select.appendChild(option);
    });
    const selected = pairs.findIndex(pair => JSON.stringify([pair.feature, pair.gene]) === chatResultState?.selectedPair);
    if (selected >= 0) select.value = String(selected);
    const chart = document.createElement("div");
    chart.id = "chat-correlation-plot";
    host.append(select, chart);
    const draw = () => {
      const pair = pairs[Number(select.value)];
      chatResultState.selectedPair = JSON.stringify([pair.feature, pair.gene]);
      Plotly.react(chart, [{type:"scatter", mode:"markers", x:pair.x, y:pair.y,
        text:pair.labels, customdata:pair.n_cells, marker:{size:9, color:"#0f807c"},
        hovertemplate:"%{text}<br>RNA: %{x:.3f}<br>Measurement: %{y:.3f}<br>Matched observations: %{customdata}<extra></extra>"}],
        {height:440, margin:{l:85,r:25,t:45,b:70},
         title:{text:`${pair.feature} / ${pair.gene}: ${spec.unit}`,font:{size:14}},
         xaxis:{title:{text:`${pair.gene}: mean RNA expression`}},
         yaxis:{title:{text:`${pair.feature}: mean ${spec.y_label}`}}},
        {responsive:true,displaylogo:false});
    };
    select.addEventListener("change", draw);
    draw();
    return;
  }
  if (spec.kind.startsWith("integrated_")) {
    await ScalableIntegrated.mount(host,{...integratedOptions(jobId,spec.kind,spec.cell_state,spec.modality,spec.source),...spec,externalPdf:false});
    return;
  }
  if (spec.kind === "volcano") {
    drawChatVolcano(host, result);
    return;
  }
  // A CombPlot answer: severity_gradient, coexpression_module and dose_response
  // all return one. Without this the panel said "no figure" for three of the
  // protocols that do the most work.
  if (spec.kind === "combplot" && (spec.genes || []).length) {
    try {
      const bits = [`genes=${encodeURIComponent(spec.genes.join(","))}`, "min_cells=5", "unit=donor"];
      if (spec.group_by) bits.push(`group_by=${encodeURIComponent(spec.group_by)}`);
      bits.push("deferred=true");
      const data = await explorePayloadCache.fetch(apiPath(`/api/jobs/${jobId}/combplot?${bits.join("&")}`),
        message => {if (isCurrent()) host.textContent = message;});
      if (!isCurrent()) return;
      renderCombPlotFigure("chat-plot", data);
    } catch (err) {
      if (!isCurrent()) return;
      host.innerHTML = `<span class="warn">${escapeHtml(err.message)}</span>`;
    }
    return;
  }
  // A bar chart or a heatmap is drawn from the table the answer already
  // carries, so neither needs a second request.
  if (spec.kind === "gradient") { drawChatGradient(spec); return; }
  if (spec.kind === "frequency") { drawChatFrequency(spec); return; }
  if (spec.kind === "signature") { drawChatSignature(spec); return; }
  if (spec.kind === "barchart") { drawChatBars(result, spec); return; }
  if (spec.kind === "heatmap") { drawChatHeatmap(result); return; }
  if (spec.kind === "dotplot" && (spec.genes || []).length) {
    try {
      const data = await explorePayloadCache.fetch(
        apiPath(`/api/jobs/${jobId}/dotplot?genes=${encodeURIComponent(spec.genes.join(","))}`));
      if (!isCurrent()) return;
      renderDotPlotFigure("chat-plot", data);
    } catch (err) {
      if (!isCurrent()) return;
      host.innerHTML = `<span class="warn">${escapeHtml(err.message)}</span>`;
    }
    return;
  }
  // A regulatory network, drawn from the nodes and edges the answer already carries.
  if (spec.kind === "network") { drawChatNetwork(result, spec); return; }
  host.innerHTML = "<span class=\"warn\">This answer has no figure; the table holds the result.</span>";
}

var chatNetworkCy = null;

/* The regulatory network a differential implies: the features that moved, and the factors
 * the cell state's regulatory model puts above them.
 *
 * THE RULES ARE THE SITE'S, NOT MINE. scalable_viewer/grn_network.py applies them and
 * records where each came from; this only draws what that returns. Nathan's own
 * instruction, quoted there: the targets are the features on screen, and "The TFs do not
 * need to be regulated themselves since their activity but not expression might be
 * changed."
 *
 * SO A NODE HAS THREE COLOUR STATES, NOT TWO. `colour_by` says which number paints it:
 * its differential EXPRESSION, or its differential ACTIVITY when only the activity moved,
 * or neither. A factor that acts without changing its own transcript is the whole reason
 * the activity layer exists, so painting it grey would hide the finding, and painting it
 * as a measured zero would invent one. Activity-coloured nodes carry a dashed rim, which
 * is what the site's legend promises.
 */
function drawChatNetwork(result, spec) {
  const host = document.getElementById("chat-plot");
  const nodes = result.nodes || [];
  const edges = result.edges || [];
  if (!nodes.length) {
    host.innerHTML = `<span class="warn">${result.note || "No regulator reaches these features."}</span>`;
    return;
  }
  if (typeof cytoscape !== "function") {
    host.innerHTML = "<span class=\"warn\">Cytoscape did not load, so the network cannot be drawn.</span>";
    return;
  }
  if (chatNetworkCy) {
    try { chatNetworkCy.destroy(); } catch (err) { /* already gone */ }
    chatNetworkCy = null;
  }

  // A DIVERGING RAMP ON THE FOLD CHANGE, GREY WHERE THERE IS NO ROW. Explicit hex, so the
  // ramp is the same on every machine, and no rainbow.
  const ramp = ["#2166ac", "#67a9cf", "#d1e5f0", "#fddbc7", "#ef8a62", "#b2182b"];
  const fade = "#cbd5e1";
  const colourFor = (node) => {
    const by = String(node.colour_by || "none");
    if (by === "none") return fade;
    const raw = by === "activity" ? node.activity_log2fc : node.expression_log2fc;
    if (raw === null || raw === undefined || raw === "") return fade;
    const fc = Number(raw);
    if (!Number.isFinite(fc)) return fade;
    // Saturate at |2| so one extreme feature does not flatten every other colour.
    const t = Math.max(0, Math.min(1, (fc + 2) / 4));
    return ramp[Math.min(ramp.length - 1, Math.floor(t * ramp.length))];
  };
  const four = (v) => (v !== null && v !== undefined && v !== "" && Number.isFinite(Number(v))
    ? Number(v).toPrecision(3) : "not reported");

  const elements = [];
  nodes.forEach((n) => {
    elements.push({
      data: {
        id: n.id,
        label: n.label || n.id,
        role: n.role,
        colour: colourFor(n),
        shape: n.role === "factor" ? "diamond" : "ellipse",
        // The rim states WHICH number the colour came from.
        rim: n.colour_by === "activity" ? "dashed" : "solid",
        size: n.role === "factor" ? 30 : 22,
        // The hover carries the number the colour did NOT use, so both are readable.
        tip: n.role === "factor"
          ? `${n.id}: activity log2FC ${four(n.activity_log2fc)} (FDR ${four(n.activity_fdr)}), `
            + `expression log2FC ${four(n.expression_log2fc)}, `
            + `${n.n_targets_here} target(s) here`
          : `${n.id}: expression log2FC ${four(n.expression_log2fc)} (FDR ${four(n.expression_fdr)})`,
      },
    });
  });
  edges.forEach((e, i) => {
    elements.push({ data: { id: `e${i}`, source: e.source, target: e.target, score: e.score } });
  });

  // The edge score sets the line width, scaled to THIS network's own range, so a network
  // of weak edges is still readable and a strong one is not all maximum width.
  const range = (spec && spec.edge_score_range) || result.edge_score_range || null;
  const lo = range ? Number(range[0]) : 0;
  const hi = range ? Number(range[1]) : 1;
  const span = hi > lo ? hi - lo : 1;

  chatNetworkCy = cytoscape({
    container: host,
    elements,
    style: [
      {
        selector: "node",
        style: {
          "background-color": "data(colour)",
          shape: "data(shape)",
          label: "data(label)",
          color: "#0f172a",
          "font-size": 11,
          "text-valign": "center",
          "text-halign": "center",
          width: "data(size)",
          height: "data(size)",
          "border-width": 2,
          "border-style": "data(rim)",
          "border-color": "#0f172a",
        },
      },
      {
        selector: "edge",
        style: {
          width: (edge) => {
            const s = Number(edge.data("score"));
            if (!Number.isFinite(s)) return 1.2;
            return Math.max(1, Math.min(9, 1 + ((s - lo) / span) * 8));
          },
          "line-color": "#94a3b8",
          "target-arrow-color": "#94a3b8",
          "target-arrow-shape": "triangle",
          "curve-style": "bezier",
          opacity: 0.8,
        },
      },
      { selector: "node:selected", style: { "border-width": 4, "border-color": "#0f172a" } },
    ],
    layout: {
      name: "cose", animate: true, fit: true, padding: 36, randomize: true,
      idealEdgeLength: 80, nodeOverlap: 8, componentSpacing: 90,
    },
  });
  chatNetworkCy.on("mouseover", "node", (event) => {
    setDifferentialNetworkHoverTooltip(event.target.data("tip"), event.renderedPosition);
  });
  chatNetworkCy.on("mouseout", "node", () => setDifferentialNetworkHoverTooltip(""));
}

/* A volcano drawn from the differential table the answer already carries, so it
 * shows exactly the rows the table shows and needs no second request. */
function drawChatVolcano(host, result) {
  const rows = ((result.table || {}).rows) || [];
  if (!rows.length) {
    host.innerHTML = "<span class=\"warn\">No differential rows to plot.</span>";
    return;
  }
  const get = (row, name) => (Array.isArray(row)
    ? row[((result.table.columns || []).indexOf(name))] : row[name]);
  const x = [], y = [], text = [], color = [];
  rows.forEach((row) => {
    const rawFold = get(row, "log2fc"), rawFdr = get(row, "fdr");
    if (rawFold === null || rawFold === undefined || rawFold === "" || rawFdr === null || rawFdr === undefined || rawFdr === "") return;
    const fc = Number(rawFold), fdr = Number(rawFdr);
    if (!Number.isFinite(fc) || !Number.isFinite(fdr) || fdr < 0 || fdr > 1) return;
    // A reported FDR of 0 is below the smallest float the table stores, so it is
    // drawn at the top of the axis rather than dropped.
    const safe = fdr > 0 ? fdr : 1e-300;
    x.push(fc);
    y.push(-Math.log10(safe));
    text.push(`${get(row, "gene")}<br>log2FC ${fc.toFixed(3)}<br>FDR ${fdr.toExponential(2)}`);
    color.push(fc >= 0 ? "#B2182B" : "#2166AC");
  });
  Plotly.newPlot("chat-plot", [{
    type: "scatter", mode: "markers", x, y, text, hoverinfo: "text",
    marker: { size: 16, color, opacity: 0.85, line: { width: 1, color: "#FFFFFF" } },
  }], {
    margin: { l: 60, r: 20, t: 20, b: 50 },
    xaxis: { title: { text: "log2 fold change", font: { size: 11 } }, zeroline: true },
    yaxis: { title: { text: "-log10 FDR", font: { size: 11 } } },
    height: 360, showlegend: false,
  }, { responsive: true, displaylogo: false });
}

/* The "Filter data to display" rows, translated for the DotPlot and CombPlot.
 *
 * Annotation 1 and Annotation 2 each name one obs column and one level of it.
 * The two gene-set routes read them as subset_by/subset_values and
 * subset2_by/subset2_values, and keep only the cells that satisfy both.
 *
 * A level goes across whole. preGOLD2 carries the level "I,II", so splitting a
 * value on a comma here would ask the server for two levels that do not exist
 * and the plot would come back unfiltered. URLSearchParams encodes the comma.
 *
 * "All" is the empty value, and an empty field or value adds no parameter, so a
 * panel nobody has filtered sends the request it sent before.
 */
function appendGeneSetSubsetParams(params, panelKey) {
  [[1, "subset"], [2, "subset2"]].forEach(([index, prefix]) => {
    const fieldSelect = document.getElementById(panelElementId(panelKey, `filter${index}-field`));
    const valueSelect = document.getElementById(panelElementId(panelKey, `filter${index}-values`));
    if (!fieldSelect || !valueSelect) {
      return;
    }
    const field = String(fieldSelect.value || "").trim();
    const value = String(valueSelect.value || "");
    if (!field || !value) {
      return;
    }
    params.set(`${prefix}_by`, field);
    params.append(`${prefix}_values`, value);
  });
  return params;
}

/* A bar chart from the answer's own table: the last numeric column is the
 * value, the first column is the label. Used by composition_shift, where the
 * value is a log2 ratio and the sign matters. */

/* A heatmap from the answer's table, drawn as rectangles rather than a Plotly
 * heatmap trace: a heatmap trace exports as a raster image, and these figures
 * have to stay vector. Used by annotation_concordance, where the value is the
 * fraction of a cell state carrying each label of the second annotation. */
function drawChatHeatmap(result) {
  const table = result.table || {};
  const rows = table.rows || [];
  const columns = table.columns || [];
  if (!rows.length) {
    document.getElementById("chat-plot").innerHTML =
      "<span class=\"warn\">No rows to plot.</span>";
    return;
  }
  const get = (row, i) => (Array.isArray(row) ? row[i] : row[columns[i]]);
  const yLabels = [...new Set(rows.map((r) => String(get(r, 0))))];
  const xLabels = [...new Set(rows.map((r) => String(get(r, 1))))];
  const valueAt = columns.length - 1;
  let maximum = 0;
  rows.forEach((r) => { maximum = Math.max(maximum, Number(get(r, valueAt)) || 0); });

  const shapes = [], hx = [], hy = [], htext = [];
  rows.forEach((r) => {
    const yi = yLabels.indexOf(String(get(r, 0)));
    const xi = xLabels.indexOf(String(get(r, 1)));
    const value = Number(get(r, valueAt)) || 0;
    const strength = maximum > 0 ? value / maximum : 0;
    // White at zero through to red at the maximum, the same ramp the DotPlot uses.
    const channel = Math.round(255 - strength * (255 - 178));
    shapes.push({
      type: "rect", xref: "x", yref: "y",
      x0: xi - 0.5, x1: xi + 0.5, y0: yi - 0.5, y1: yi + 0.5,
      fillcolor: `rgb(${channel > 178 ? 255 : 178}, ${channel}, ${channel})`,
      line: { width: 0.4, color: "#E6E6E6" }, layer: "below",
    });
    hx.push(xi); hy.push(yi);
    htext.push(`${get(r, 0)}<br>${get(r, 1)}<br>${columns[valueAt]}: ${value}`);
  });
  Plotly.newPlot("chat-plot", [{
    type: "scatter", mode: "markers", x: hx, y: hy,
    marker: { size: 18, opacity: 0 }, text: htext, hoverinfo: "text",
  }], {
    shapes,
    margin: { l: 200, r: 20, t: 20, b: 150 },
    xaxis: { tickvals: xLabels.map((_, i) => i), ticktext: xLabels,
             tickangle: -45, tickfont: { size: 9 }, range: [-0.5, xLabels.length - 0.5],
             showgrid: false, zeroline: false },
    yaxis: { tickvals: yLabels.map((_, i) => i), ticktext: yLabels,
             tickfont: { size: 9 }, range: [-0.5, yLabels.length - 0.5],
             showgrid: false, zeroline: false },
    height: Math.max(280, 22 * yLabels.length + 180), showlegend: false,
  }, { responsive: true, displaylogo: false });
}

/* The figure for an association that came from a statistical test.
 *
 * One panel per gene. Each point is one donor: the clinical variable across,
 * that donor's pseudobulk level of the gene up, and the fitted line through
 * them. The slope and R-squared are printed on the panel, because a rank
 * correlation alone can be high while the gene barely moves.
 *
 * This replaces a CombPlot, which drew all 39 cell states for a correlation
 * computed inside one of them. Only the donors contributing to that one cell
 * state appear here, which is what the question asked about.
 */
function drawChatGradient(spec) {
  const host = document.getElementById("chat-plot");
  const points = spec.points || {};
  const genes = Object.keys(points);
  if (!host) return;
  if (!genes.length) {
    host.innerHTML = "<span class=\"warn\">No per-donor points to plot.</span>";
    return;
  }
  const columns = Math.min(3, genes.length);
  const rows = Math.ceil(genes.length / columns);
  const traces = [];
  const layout = {
    showlegend: false,
    margin: { l: 56, r: 16, t: 44, b: 52 },
    height: Math.max(280, rows * 210 + 60),
    annotations: [],
    grid: { rows, columns, pattern: "independent",
            xgap: 0.16, ygap: 0.3 },
  };
  genes.forEach((gene, index) => {
    const entry = points[gene];
    const axis = index === 0 ? "" : String(index + 1);
    traces.push({
      type: "scatter", mode: "markers",
      x: entry.x, y: entry.y,
      marker: { size: 9, color: "#2166AC", opacity: 0.7,
                line: { width: 0.5, color: "#FFFFFF" } },
      text: (spec.donors || []).map((d, i) =>
        `${d}<br>${spec.covariate}: ${entry.x[i]}<br>${gene}: ${entry.y[i]}`),
      hoverinfo: "text",
      xaxis: `x${axis}`, yaxis: `y${axis}`,
    });
    // The fitted line, as two points: a straight line is one 2-point path.
    const lo = Math.min(...entry.x), hi = Math.max(...entry.x);
    traces.push({
      type: "scatter", mode: "lines",
      x: [lo, hi],
      y: [entry.slope * lo + entry.intercept, entry.slope * hi + entry.intercept],
      line: { color: "#B2182B", width: 2 }, hoverinfo: "skip",
      xaxis: `x${axis}`, yaxis: `y${axis}`,
    });
    layout[`xaxis${axis}`] = {
      title: { text: spec.covariate, font: { size: 10 } }, tickfont: { size: 9 },
      zeroline: false,
    };
    if(spec.levels){layout[`xaxis${axis}`].tickvals=spec.levels.map((_,i)=>i);layout[`xaxis${axis}`].ticktext=spec.levels;}
    layout[`yaxis${axis}`] = {
      title: { text: gene, font: { size: 11 } }, tickfont: { size: 9 },
      zeroline: false, rangemode: "tozero",
    };
    layout.annotations.push({
      text: `rho ${entry.rho}  slope ${entry.slope}  R² ${entry.r2}`,
      xref: `x${axis} domain`, yref: `y${axis} domain`,
      x: 0, y: 1.14, showarrow: false,
      font: { size: 9, color: "#555555" }, xanchor: "left",
    });
  });
  Plotly.newPlot("chat-plot", traces, layout,
                 { responsive: true, displaylogo: false });
}

/* Cell frequency, two groups side by side.
 *
 * One pair of bars per cell state: each group's mean share of a donor's own
 * cells. A log ratio on its own cannot say whether a state is common in both
 * groups or rare in both, and that is usually the first thing worth knowing.
 * A state whose rank test clears 0.05 is marked.
 */

/* Who carries a signature: genes down, donors across, ordered by score.
 *
 * Each cell is a gene's standardised level in one donor, drawn as a rectangle
 * so the figure stays vector; a Plotly heatmap trace exports as a raster. Above
 * the matrix sits each donor's aggregate score and a band naming their group,
 * so a signature carried by a subset shows as colour collecting at one end
 * rather than spreading across the ranking.
 */
function drawChatSignature(spec) {
  const host = document.getElementById("chat-plot");
  const genes = spec.genes || [];
  const donors = spec.donors || [];
  const z = spec.z || [];
  if (!host) return;
  if (!genes.length || !donors.length) {
    host.innerHTML = "<span class=\"warn\">No signature to plot.</span>";
    return;
  }
  const groups = spec.groups || [];
  const levels = [...new Set(groups.filter(Boolean))];
  const groupColour = ["#B2182B", "#2166AC", "#4D9221", "#9970AB"];

  // Colour scale: blue low, white at the mean, red high, clipped at +/- 2 SD.
  const shapes = [];
  const clip = 2;
  z.forEach((row, gi) => {
    row.forEach((value, di) => {
      const t = Math.max(-1, Math.min(1, value / clip));
      const colour = t >= 0
        ? `rgb(${Math.round(255 - t * 77)}, ${Math.round(255 - t * 231)}, ${Math.round(255 - t * 212)})`
        : `rgb(${Math.round(255 + t * 222)}, ${Math.round(255 + t * 152)}, ${Math.round(255 + t * 60)})`;
      shapes.push({
        type: "rect", xref: "x", yref: "y",
        x0: di - 0.5, x1: di + 0.5, y0: gi - 0.5, y1: gi + 0.5,
        fillcolor: colour, line: { width: 0 }, layer: "below",
      });
    });
  });
  // The group band, one rectangle per donor, on its own axis above the matrix.
  groups.forEach((group, di) => {
    const index = Math.max(0, levels.indexOf(group));
    shapes.push({
      type: "rect", xref: "x", yref: "paper",
      x0: di - 0.5, x1: di + 0.5, y0: 1.0, y1: 1.03,
      fillcolor: groupColour[index % groupColour.length], line: { width: 0 },
    });
  });

  const traces = [{
    // The aggregate score, on its own axis above the matrix.
    type: "scatter", mode: "markers", x: donors.map((_, i) => i), y: spec.score || [],
    marker: { size: 5, color: "#333333" },
    text: donors.map((d, i) => `${d}<br>${groups[i] || ""}<br>score ${(spec.score || [])[i]}`),
    hoverinfo: "text", xaxis: "x", yaxis: "y2",
  }, {
    // Invisible points carrying the per-cell hover for the matrix.
    type: "scatter", mode: "markers",
    x: [].concat(...z.map((row, gi) => row.map((_, di) => di))),
    y: [].concat(...z.map((row, gi) => row.map(() => gi))),
    marker: { size: 6, opacity: 0 },
    text: [].concat(...z.map((row, gi) => row.map((v, di) =>
      `${genes[gi]}<br>${donors[di]}<br>z ${v}`))),
    hoverinfo: "text", xaxis: "x", yaxis: "y",
  }];

  Plotly.newPlot("chat-plot", traces, {
    shapes, showlegend: false,
    margin: { l: 110, r: 16, t: 58, b: 30 },
    height: Math.max(360, 13 * genes.length + 190),
    xaxis: { domain: [0, 1], showticklabels: false, showgrid: false, zeroline: false,
             range: [-0.5, donors.length - 0.5],
             title: { text: `${donors.length} donors, ordered by signature score`,
                      font: { size: 10 } } },
    yaxis: { domain: [0, 0.76], tickvals: genes.map((_, i) => i), ticktext: genes,
             tickfont: { size: 8 }, showgrid: false, zeroline: false,
             range: [-0.5, genes.length - 0.5], autorange: "reversed" },
    yaxis2: { domain: [0.82, 1.0], title: { text: "score", font: { size: 10 } },
              tickfont: { size: 8 }, showgrid: false, zeroline: true, anchor: "x" },
    annotations: levels.map((level, i) => ({
      text: level, xref: "paper", yref: "paper",
      x: i * 0.16, y: 1.075, showarrow: false, xanchor: "left",
      font: { size: 9, color: groupColour[i % groupColour.length] },
    })).concat([{
      text: `top ${spec.n_up} up, then the down genes`,
      xref: "paper", yref: "paper", x: 1, y: 1.075, showarrow: false,
      xanchor: "right", font: { size: 9, color: "#555555" },
    }]),
  }, { responsive: true, displaylogo: false });
}

/* A bar chart from the answer's own table.
 *
 * The column to plot is named by the answer (`value_column`), because guessing
 * the rightmost column drew nothing for GO terms, whose last column is a gene
 * list. Where no column is named, the rightmost one that actually parses as a
 * number is used, and if none does the panel says so rather than drawing empty
 * axes.
 */
function drawChatBars(result, spec) {
  const host = document.getElementById("chat-plot");
  const table = result.table || {};
  const allRows = spec.filterable ? filteredChatRows() : (table.rows || []);
  const limit = chatResultState?.limit || Math.max(1, allRows.length);
  const rows = spec.filterable ? allRows.slice(chatResultState.page*limit,(chatResultState.page+1)*limit) : allRows;
  const columns = table.columns || [];
  if (!rows.length) {
    host.innerHTML = "<span class=\"warn\">No rows to plot.</span>";
    return;
  }
  const at = (row, index) => (Array.isArray(row) ? row[index] : row[columns[index]]);
  const numeric = (index) => rows.every((r) => Number.isFinite(Number(at(r, index))));

  let valueAt = columns.indexOf((spec || {}).value_column);
  if (valueAt < 0 || !numeric(valueAt)) {
    valueAt = -1;
    for (let i = columns.length - 1; i >= 1; i -= 1) {
      if (numeric(i)) { valueAt = i; break; }
    }
  }
  if (valueAt < 0) {
    host.innerHTML = "<span class=\"warn\">No numeric column to plot; the table holds the result.</span>";
    return;
  }
  let labelAt = columns.indexOf((spec || {}).label_column);
  if (labelAt < 0) labelAt = 0;
  const signAt = columns.indexOf((spec || {}).sign_column);

  const labels = rows.map((r) => String(at(r, labelAt)));
  const values = rows.map((r) => Number(at(r, valueAt)));
  // A direction column decides the colour when the value itself is unsigned:
  // a GO Z score is always positive, but the term may be up or down.
  const colours = rows.map((r, i) => {
    if (signAt >= 0) {
      const sign = at(r, signAt);
      if (sign === null || sign === undefined || sign === "") return "#cbd5e1";
      if (Number.isFinite(Number(sign))) {
        return Number(sign) < 0 ? "#2166AC" : (Number(sign) > 0 ? "#B2182B" : "#cbd5e1");
      }
      return String(sign).toLowerCase().startsWith("d") ? "#2166AC" : "#B2182B";
    }
    return values[i] >= 0 ? "#B2182B" : "#2166AC";
  });

  Plotly.newPlot("chat-plot", [{
    type: "bar", orientation: "h", x: values, y: labels,
    marker: { color: colours, line: { width: 0 } },
    hovertemplate: `%{y}<br>${columns[valueAt]}: %{x}<extra></extra>`,
  }], {
    margin: { l: 240, r: 20, t: 20, b: 48 },
    xaxis: { title: { text: columns[valueAt], font: { size: 11 } }, zeroline: true },
    yaxis: { automargin: true, tickfont: { size: 9 },
             categoryorder: "array", categoryarray: labels.slice().reverse() },
    height: Math.max(280, 22 * labels.length + 90), showlegend: false,
  }, { responsive: true, displaylogo: false });
}

/* Cell frequency, two groups per cell type.
 *
 * A pair of bars per cell state, sky blue for the reference group and light red
 * for the case group, so the same cell type is read side by side. Each bar
 * carries the standard error of its mean and every donor as a jittered point,
 * because a mean over 141 donors and a mean over 4 are indistinguishable
 * otherwise, and the spread is usually the thing worth seeing.
 *
 * Points are drawn as inline vector circles; nothing here rasterises.
 */
function drawChatFrequency(spec) {
  const host = document.getElementById("chat-plot");
  const states = spec.states || [];
  if (!host) return;
  if (!states.length) {
    host.innerHTML = "<span class=\"warn\">No cell states to plot.</span>";
    return;
  }
  const groups = spec.groups || ["group 1", "group 2"];
  const counts = spec.n_donors || [0, 0];
  const pvals = spec.p || [];

  // The server orders the groups reference first, taking the control side from
  // the contrast's own control_label, so the first series is always the
  // reference. An earlier version re-guessed it here with a regex for
  // control/non/healthy, which matched nothing in "GOLD I, II" against
  // "GOLD IV" and painted the milder stage red.
  const SKY = "#87CEEB";        // reference group, drawn first
  const LIGHT_RED = "#F08080";  // case group
  const colourA = SKY;
  const colourB = LIGHT_RED;

  // Widest first, so the comparison worth making is at the left.
  const LIMIT = 14;
  const shown = states.slice(0, LIMIT);
  const hidden = states.length - shown.length;
  const labels = shown.map((s, i) => (pvals[i] < 0.05 ? `${s} *` : s));

  const traces = [
    { type: "bar", name: `${groups[0]} (${counts[0]})`, x: labels,
      y: (spec.a || []).slice(0, shown.length),
      error_y: { type: "data", array: (spec.a_sem || []).slice(0, shown.length),
                 visible: true, color: "#555555", thickness: 1, width: 3 },
      marker: { color: colourA, line: { color: "#4F4F4F", width: 0.6 } },
      offsetgroup: "a",
      hovertemplate: `%{x}<br>${groups[0]}: %{y:.5f}<extra></extra>` },
    { type: "bar", name: `${groups[1]} (${counts[1]})`, x: labels,
      y: (spec.b || []).slice(0, shown.length),
      error_y: { type: "data", array: (spec.b_sem || []).slice(0, shown.length),
                 visible: true, color: "#555555", thickness: 1, width: 3 },
      marker: { color: colourB, line: { color: "#4F4F4F", width: 0.6 } },
      offsetgroup: "b",
      hovertemplate: `%{x}<br>${groups[1]}: %{y:.5f}<extra></extra>` },
  ];

  // One point per donor, jittered inside its own bar. A deterministic offset,
  // not a random one, so the figure is identical every time it is drawn.
  const jitter = (n, index) => (n <= 1 ? 0 : ((index / (n - 1)) - 0.5) * 0.26);
  [["a_points", -0.2, groups[0]], ["b_points", 0.2, groups[1]]].forEach(
    ([key, shift, name]) => {
      const px = [], py = [], ptext = [];
      (spec[key] || []).slice(0, shown.length).forEach((values, si) => {
        (values || []).forEach((value, di) => {
          px.push(si + shift + jitter(values.length, di));
          py.push(value);
          ptext.push(`${shown[si]}<br>${name}<br>${value}`);
        });
      });
      traces.push({
        type: "scatter", mode: "markers", x: px, y: py,
        marker: { size: 4, color: "#2F2F2F", opacity: 0.45,
                  line: { width: 0 } },
        text: ptext, hoverinfo: "text", showlegend: false,
        xaxis: "x2", yaxis: "y",
      });
    });

  Plotly.newPlot("chat-plot", traces, {
    barmode: "group", bargap: 0.3, bargroupgap: 0.08,
    margin: { l: 74, r: 20, t: 54, b: 168 },
    xaxis: { tickvals: labels.map((_, i) => i), ticktext: labels,
             tickangle: -45, tickfont: { size: 9 }, showgrid: false,
             range: [-0.6, shown.length - 0.4] },
    // A second x-axis on the same range carries the donor points, so their
    // numeric positions are not snapped to the category centres.
    xaxis2: { overlaying: "x", range: [-0.6, shown.length - 0.4],
              showticklabels: false, showgrid: false, zeroline: false },
    yaxis: { title: { text: "share of a donor's cells", font: { size: 11 } },
             tickfont: { size: 9 }, rangemode: "tozero" },
    height: 460,
    legend: { orientation: "h", y: 1.1, x: 0 },
    annotations: [{
      text: `each point is one donor  ·  bars are mean ± SEM  ·  * rank test below 0.05`
            + (hidden > 0 ? `  ·  ${shown.length} of ${states.length} states shown` : ""),
      xref: "paper", yref: "paper", x: 1, y: 1.1, showarrow: false,
      xanchor: "right", font: { size: 9, color: "#555555" },
    }],
  }, { responsive: true, displaylogo: false });
}


function existingInspectionText(info, selected) {
  if (!info.embedding_key) return "UMAP or t-SNE coordinates missing. Please select Supervised or Unsupervised to assign coordinates before proceeding.";
  if (!selected) return "Cell-state annotation could not be identified. Select a column before running.";
  return info.method === "local_model" ? "AI suggested cell states; review the selections." : "Input selections ready. Review or change them above.";
}

function renderExistingDetails(info, selected, reset = false) {
  const details = document.getElementById("existing-input-details");
  const content = document.getElementById("existing-input-details-content");
  if (!details || !content) return;
  content.replaceChildren();
  const table = document.createElement("table");
  const row = (label, value) => {
    const tr = document.createElement("tr");
    const th = document.createElement("th"); th.scope = "row"; th.textContent = label;
    const td = document.createElement("td"); td.textContent = value;
    tr.append(th, td); table.append(tr);
  };
  row("Selected cell states", selected?.key || "Not selected");
  row("Selected counts", document.getElementById("existing-counts-source")?.selectedOptions[0]?.textContent || "Automatic");
  row("Selected layout", document.getElementById("existing-embedding-key")?.selectedOptions[0]?.textContent || "Missing");
  row("Annotation suggestion", info.method === "local_model" ? `Local model: ${info.model || "configured model"}` : "Saved annotation metadata / column names");
  if (info.reason) row("AI reasoning", info.reason);
  (info.inputs || []).forEach(input => {
    row(input.filename, `Detected counts: ${input.count_source || "not identified"}; saved layouts: ${(input.embeddings || []).join(", ") || "none"}; mitochondrial genes: ${input.mitochondrial_genes}.`);
    if (input.count_note) row("Counts note", input.count_note);
  });
  (info.warnings || []).forEach(note => row("Review", note));
  if (selected?.missing_cells) row("Unassigned", `${selected.missing_cells} cells without labels are retained.`);
  if (selected?.kind === "cluster") row("Labels", "Supplied cluster IDs are retained; biological names are not inferred.");
  content.append(table);
  const summary = details.querySelector("summary");
  if (summary) summary.textContent = `Input details${info.warnings?.length ? ` · ${info.warnings.length} to review` : ""}`;
  details.classList.remove("hidden");
  if (reset) details.open = false;
}

async function loadExistingAnnotations(jobId, savedSelection, savedSettings = {}) {
  const select = document.getElementById("existing-state-column");
  const status = document.getElementById("existing-annotation-status");
  if (!select || !status || !jobId) return;
  const counts = document.getElementById("existing-counts-source");
  const layout = document.getElementById("existing-embedding-key");
  const sameJob = select.dataset.jobId === jobId;
  const priorCounts = savedSettings?.existing_counts_source || (sameJob ? counts?.value : "");
  const priorLayout = savedSettings?.existing_embedding_key || (sameJob ? layout?.value : "");
  if (counts) { counts.disabled = true; counts.replaceChildren(new Option("Inspecting counts…", "auto")); }
  if (layout) { layout.disabled = true; layout.replaceChildren(new Option("Inspecting layouts…", "")); }
  const session = jobSessionGeneration;
  const request = String(Number(select.dataset.inspectionRequest || 0) + 1);
  select.dataset.inspectionRequest = request;
  const previous = savedSelection || (select.dataset.jobId === jobId ? select.value : "");
  const current = () => session === jobSessionGeneration && document.getElementById("qc-job-id").value === jobId &&
    select.dataset.inspectionRequest === request;
  select.dataset.loading = "true";
  select.replaceChildren(new Option("Inspecting annotations…", ""));
  status.textContent = "Inspecting existing annotations… Ambiguous columns are checked by the local model (up to 30 seconds).";
  select.disabled = true;
  updateAnalysisRunControl();
  try {
    const response = await fetch(apiPath(`/jobs/${encodeURIComponent(jobId)}/existing-annotations`));
    const info = await parseApiResponse(response);
    if (!current()) return;
    if (!response.ok) throw new Error(info.detail || "Unable to inspect annotations.");
    select.replaceChildren();
    select.add(new Option("Select existing cell states / clusters", ""));
    for (const candidate of info.candidates) {
      select.add(new Option(`${candidate.key} (${candidate.categories} groups${candidate.likely_covariate ? "; likely covariate" : ""})`, candidate.key));
    }
    const choice = previous || info.selected || "";
    select.value = info.candidates.some(c => c.key === choice) ? choice : "";
    select.dataset.jobId = jobId;
    const selected = info.candidates.find(c => c.key === select.value);
    if (counts) {
      const detected = info.inputs?.map(input => input.count_source || "none");
      counts.replaceChildren(new Option(`Automatic${detected?.length ? ` (${[...new Set(detected)].join(", ")})` : ""}`, "auto"));
      (info.count_candidates || []).forEach(candidate => counts.add(new Option(candidate.label, candidate.key)));
      counts.value = (info.count_candidates || []).some(c => c.key === priorCounts) ? priorCounts : "auto";
    }
    if (layout) {
      layout.replaceChildren(new Option("Select saved UMAP / t-SNE", ""));
      (info.embedding_candidates || []).forEach(candidate => layout.add(new Option(candidate.label, candidate.key)));
      const wanted = priorLayout || info.embedding_key;
      layout.value = (info.embedding_candidates || []).some(c => c.key === wanted) ? wanted : "";
    }
    const refresh = () => {
      const chosen = info.candidates.find(c => c.key === select.value);
      status.textContent = existingInspectionText({...info, embedding_key: layout ? layout.value : info.embedding_key}, chosen);
      renderExistingDetails(info, chosen);
      updateAnalysisRunControl();
    };
    select.onchange = refresh;
    if (layout) layout.onchange = refresh;
    if (counts) counts.onchange = refresh;
    refresh();
    const mito = document.querySelector('#qc-form [name="mit_percent"]');
    if (mito && info.inputs?.length) {
      const unavailable = info.inputs.every(input => input.mitochondrial_genes === 0);
      mito.disabled = unavailable;
      mito.title = unavailable ? "Mitochondrial genes were not supplied; this filter cannot be evaluated." : "";
      const label = mito.closest(".field")?.querySelector("span");
      if (label) label.textContent = unavailable ? "Mito % (unavailable)" : "Mito %";
    }
    renderExistingDetails(info, selected, true);
  } catch (error) {
    if (current()) status.textContent = error.message;
  } finally {
    if (current()) {
      select.disabled = false;
      if (counts) counts.disabled = false;
      if (layout) layout.disabled = false;
      select.dataset.loading = "false";
      updateAnalysisRunControl();
    }
  }
}

function syncAnalysisControls() {
  const control = document.getElementById("analysis-mode");
  if (!control) return; // standalone discover/viewer owns its controls
  const mode = control.value;
  if (mode !== "existing") {
    const mito = document.querySelector('#qc-form [name="mit_percent"]');
    if (mito) {
      mito.disabled = false;
      mito.title = "";
      const label = mito.closest(".field")?.querySelector("span");
      if (label) label.textContent = "Mito %";
    }
  }
  document.getElementById("existing-input-help")?.classList.toggle("hidden", mode !== "existing");
  document.querySelectorAll(".sample-file").forEach(input => { input.accept = mode === "existing" ? ".h5ad" : ".h5,.h5ad"; });
  const qcPanel = document.getElementById("qc-panel");
  if (qcPanel) qcPanel.dataset.analysisMode = mode;
  document.getElementById("analysis-clustering-options")?.classList.toggle("hidden", ["supervised", "existing"].includes(mode));
  document.getElementById("existing-annotation-options")?.classList.toggle("hidden", mode !== "existing");
  const reference = document.getElementById("reference-select");
  reference?.closest(".field")?.classList.toggle("hidden", mode === "unsupervised");
  if (reference) reference.required = !["unsupervised", "existing"].includes(mode);
  if (reference) {
    const none = reference.querySelector('option[data-existing-none]');
    if (mode === "existing" && !none) {
      const option = new Option("None (reuse supplied annotations)", "");
      option.dataset.existingNone = "true";
      reference.insertBefore(option, reference.firstChild);
    } else if (mode !== "existing" && none) {
      const wasEmpty = reference.value === "";
      none.remove();
      if (wasEmpty && reference.options.length) reference.selectedIndex = 0;
    }
  }
  const referenceLabel = document.querySelector('label[for="reference-select"]');
  if (referenceLabel) referenceLabel.textContent = mode === "existing" ? "Reference (optional prediction models)" : "Reference";
  document.getElementById("reference-preview-panel")?.classList.toggle("hidden", Boolean(currentJobStatus) || ["unsupervised", "existing"].includes(mode));
  const cutoff = document.querySelector('#qc-form [name="align_cutoff"]');
  cutoff?.closest(".field")?.classList.toggle("hidden", ["unsupervised", "existing"].includes(mode));
  const heading = document.querySelector("#qc-panel h2");
  if (heading) heading.textContent = mode === "existing" ? "2. QC and existing annotations" : mode === "supervised" ? "2. QC and alignment" : mode === "unsupervised" ? "2. QC and ICGS3 clustering" : "2. QC, alignment and ICGS3 clustering";
  const imputeField = document.getElementById("qc-impute-modality-field");
  const imputeRow = document.getElementById("qc-impute-row");
  const ambientRow = document.getElementById("qc-ambient-row");
  if (imputeField && imputeRow && ambientRow) {
    (mode === "existing" ? ambientRow : imputeRow).append(imputeField);
    imputeRow.classList.toggle("hidden", mode === "existing");
  }
  updateImputeModalityField();
  if (mode === "unsupervised") {
    document.getElementById("qc-impute-modality-field")?.classList.add("hidden");
    const impute = document.getElementById("qc-impute-modality-select");
    if (impute) impute.value = "none";
  }
}

function completedDifferentialLabel(entry, populationOptions) {
  let column = "";
  try { column = JSON.parse(entry.contrast || "{}").population_col || ""; } catch (_) {}
  const label = populationOptions.find(option => option.value === column)?.label || column;
  return `${modalityDefinition(entry.modality).label}: ${entry.comparison}${label ? ` (${label})` : ""}`;
}

function populateCompletedDifferentialChoices(select, state, populationOptions) {
  const options = (state?.completed_comparisons || []).map(entry =>
    ({value: entry.id, label: completedDifferentialLabel(entry, populationOptions)}));
  if (state?.status !== "completed") options.unshift({value:"",label:"Select a saved comparison"});
  populateSingleSelect(select, options, state?.run_id);
  if (state?.status !== "completed") select.value = "";
}

function initializeBothPanelModes(jobId) {
  if (currentAnalysisMode !== "both") return;
  VISUALIZATION_PANELS.forEach(panel => {
    const mode = document.getElementById(panelElementId(panel, "mode"));
    if (mode && mode.dataset.bothDefaultsJobId !== jobId) {
      mode.value = "cluster";
      mode.dataset.bothDefaultsJobId = jobId;
    }
  });
}

function applyBothUmapDefaults(panelKey, jobId, info) {
  if (currentAnalysisMode !== "both") return;
  const color = document.getElementById(panelElementId(panelKey, "colorby"));
  if (!color || color.dataset.bothDefaultsJobId === jobId) return;
  const branch = panelKey === "viz1" ? "supervised" : "unsupervised";
  const key = branch === "supervised" ? "supervised_state" : "unsupervised_cluster";
  const colorValue = key === info.cluster_key ? "" : key;
  const fields = ["x", "y"].map((axis, i) => (info.numeric_variables || []).find(entry =>
    entry.field === `umap_${branch}_${axis}` || entry.label === `${branch === "supervised" ? "Supervised" : "Unsupervised"} UMAP ${i + 1}`));
  if (!fields.every(Boolean) || !Array.from(color.options).some(option => option.value === colorValue)) return;
  color.value = colorValue;
  ["xfield", "yfield"].forEach((axis, i) => {
    document.getElementById(panelElementId(panelKey, axis)).value = fields[i].field;
  });
  color.dataset.bothDefaultsJobId = jobId;
}

function renderAnalysisLayers(jobId) {
  if (window.__SCALABLE_DISCOVER__) return;
  const form = document.getElementById("results-form");
  let field = document.getElementById("analysis-layer-field");
  const layers = currentAnalysisLayers?.layers || [];
  if (layers.length < 2) {field?.remove(); return;}
  if (!field) {
    field = document.createElement("label"); field.id = "analysis-layer-field"; field.className = "field";
    const caption = document.createElement("span"); caption.textContent = "Cell-state layer";
    const select = document.createElement("select"); select.id = "analysis-layer-select";
    field.append(caption, select); form.prepend(field);
    select.addEventListener("change", () => {
      const id = getResultsJobId();
      document.cookie = `scalable_layer_${id}=${encodeURIComponent(select.value)}; path=${APP_ROOT_PATH || "/"}; SameSite=Lax`;
      window.location.reload();
    });
  }
  const select = field.querySelector("select");
  const identity = JSON.stringify(layers.map(entry => [entry.key, entry.label]));
  if (select.dataset.identity !== identity) {
    select.replaceChildren(...layers.map(entry => {
      const option = document.createElement("option"); option.value = entry.key; option.textContent = entry.label || entry.key; return option;
    }));
    select.dataset.identity = identity;
  }
  select.value = activeAnalysisLayer || currentAnalysisLayers.default;
}

function renderClusterAssociations(panelKey, payload) {
  const selector = document.getElementById(panelElementId(panelKey, "association-x"));
  if (selector) {
    selector.replaceChildren(...(payload.x_fields || [{value:"unsupervised_cluster",label:"Unsupervised clusters"}]).map(field => {
      const option = document.createElement("option");
      option.value = field.value;
      option.textContent = field.label;
      return option;
    }));
    selector.value = payload.x_by || "unsupervised_cluster";
  }
  const rows = payload.rows || [];
  const largest = Math.max(1, ...rows.map(row => row.cells));
  Plotly.newPlot(panelPlotId(panelKey), [{
    type:"scatter", mode:"markers", x:rows.map(row=>row.cluster), y:rows.map(row=>row.state),
    customdata:rows.map(row=>[row.cells, row.cluster_cells, row.percent]),
    marker:{size:rows.map(row=>row.cells), sizemode:"area", sizeref:2*largest/(32*32), sizemin:3,
      color:rows.map(row=>row.percent), colorscale:"Viridis", cmin:0, cmax:100,
      colorbar:{title:{text:"% of cluster"}}, line:{width:0.5,color:"#334155"}},
    hovertemplate:"%{x} → %{y}<br>%{customdata[0]:,} shared cell barcodes<br>%{customdata[2]:.1f}% of %{customdata[1]:,} cluster cells<extra></extra>"
  }], {
    title:{text:"Supervised assignments within unsupervised clusters",font:{size:15}},
    margin:{l:200,r:90,t:48,b:110}, height:Math.max(450, 22*(payload.states?.length||0)+190),
    xaxis:{title:{text:payload.x_label || "Unsupervised cluster"},categoryorder:"array",categoryarray:payload.clusters,
      tickmode:"array",tickvals:payload.clusters,ticktext:payload.clusters,tickangle:-45,automargin:true},
    yaxis:{title:{text:"Supervised cell state"},categoryorder:"array",categoryarray:payload.states,automargin:true},
    annotations:[{text:`${payload.cells.toLocaleString()} cells; dot area = barcode count; color = % within cluster`,xref:"paper",yref:"paper",x:0,y:-0.27,showarrow:false,xanchor:"left",font:{size:10}}]
  }, {responsive:true,displaylogo:false});
  setPanelSummary(panelKey, payload.description);
}


function renderGoeliteBiomarkers(panelKey, payload) {
  const plot = document.getElementById(panelPlotId(panelKey));
  const terms = payload.terms || [];
  const significant = terms.filter((term) => term.is_selected_positive_sig);
  const other = terms.filter((term) => !term.is_selected_positive_sig);
  const trace = (rows, name, color) => ({
    x: rows.map((term) => term.z_score),
    y: rows.map((term) => term.fdr_plot),
    type: "scattergl",
    mode: "markers",
    name,
    customdata: rows.map((term) => [term.term_name, term.p_value, term.fdr, term.overlap, term.query_size,
      term.term_size, (term.overlap_genes || []).join(", ")]),
    marker: { color, size: 11, opacity: 0.95 },
    hovertemplate: "%{customdata[0]}<br>Z-score=%{x:.3f}<br>FDR=%{customdata[2]:.3e}<br>p=%{customdata[1]:.3e}"
      + "<br>Overlap %{customdata[3]} of %{customdata[4]} markers; term size %{customdata[5]}"
      + "<br>Genes: %{customdata[6]}<extra></extra>",
  });
  const zValues = terms.map((term) => term.z_score);
  const annotations = (payload.labels || []).map((label) => ({
    x: label.z_score, y: Math.log10(label.fdr_plot), text: label.term_name, showarrow: true, arrowhead: 0,
    ax: 40, ay: -24, font: { size: 11, color: label.label_color || "#111827" }, xanchor: "left",
  }));
  plot.classList.remove("hidden");
  Plotly.newPlot(plot, [trace(other, "Other BioMarkers terms", "#d1d5db"),
    trace(significant, "FDR <= 0.05 and z > 2", "#1f19c7")], {
    title: `GO-Elite BioMarkers: ${payload.population}`,
    paper_bgcolor: "rgba(0,0,0,0)",
    plot_bgcolor: "rgba(255,255,255,0.94)",
    margin: { t: 56, l: 86, r: 72, b: 72 },
    height: 620,
    xaxis: { title: "Z-Score", zeroline: false,
      range: [Math.min(-10, Math.floor(Math.min(...zValues) - 0.5)), Math.max(20, Math.ceil(Math.max(...zValues) + 2.5))] },
    yaxis: { title: "FDR", type: "log", autorange: true },
    annotations,
    showlegend: false,
  }, { responsive: true });
  plot.on("plotly_click", (event) => {
    const row = event?.points?.[0]?.customdata;
    if (row) setPanelSummary(panelKey, `${row[0]}: ${row[3]} of ${row[4]} markers overlap. Genes: ${row[6]}`);
  });
}

// Biological summaries read saved evidence. Model interpretations are separate
// from code-owned quantitative facts and links; uploaded labels never become HTML.
async function askBiologySummary() {
  clearChatOutput();
  const jobId = getResultsJobId();
  const status = document.getElementById("chat-status");
  if (!jobId) { status.textContent = "Load a completed dataset first."; return; }
  const request = chatRequest;
  const generation = explorePayloadCache.generation;
  const controller = new AbortController(); chatController = controller;
  const button=document.getElementById("chat-ai-summary");button?.setAttribute("aria-busy","true");if(button)button.disabled=true;
  const current = () => request === chatRequest && generation === explorePayloadCache.generation && jobId === getResultsJobId();
  status.textContent = "Collecting saved biological evidence…";
  try {
    while (current()) {
      const response = await fetch(apiPath(`/api/jobs/${encodeURIComponent(jobId)}/chat-summary`), {method:"POST",signal:controller.signal});
      const data = await parseApiResponse(response);
      if (!current()) return;
      if (response.status === 202) {
        status.textContent = (data.detail || "Preparing biological summary…") + (Number.isFinite(data.elapsed_seconds) ? ` (${Math.round(data.elapsed_seconds)} s elapsed)` : "");
        await new Promise((resolve, reject) => {
          const cancel = () => {clearTimeout(timer); reject(new DOMException("Aborted","AbortError"));};
          const timer = setTimeout(() => {controller.signal.removeEventListener("abort",cancel); resolve();},1500);
          controller.signal.addEventListener("abort",cancel,{once:true});
        });
        continue;
      }
      if (!response.ok) throw new Error(data.detail || `Summary failed (${response.status})`);
      renderBiologySummary(data); status.textContent = data.model?.message || "Summary ready. Interpretations and hypotheses should be checked against the linked evidence.";
      return;
    }
  } catch (error) {
    if (current() && error.name !== "AbortError") status.textContent = error.message;
  } finally {
    // A replaced request must not enable the button while its successor runs.
    if (chatController === controller) {
      chatController = null;
      button?.removeAttribute("aria-busy");
      ensureBiologySummaryButton();
    }
  }
}

function summaryResultUrl(action) {
  const url = new URL(window.location.href);
  url.search = "";
  url.searchParams.set("job_id",getResultsJobId());
  for (const key of ["view","mode","modality","layer","state","run_id","feature"]) {
    if (action[key]) url.searchParams.set(`summary_${key}`,action[key]);
  }
  return url.pathname+url.search;
}

function appendSummaryEvidenceLink(host, item) {
  const link = document.createElement("a");
  link.className = "summary-evidence-link";
  link.textContent = `${item.id}: ${item.title}`;
  link.href = summaryResultUrl(item.action);
  link.addEventListener("click", async event => {
    if (event.ctrlKey || event.metaKey || event.shiftKey || event.altKey) return;
    // Changing layer reloads the job-scoped source and every modality together.
    if (item.layer && item.layer !== activeAnalysisLayer) return;
    event.preventDefault();
    try { await openSummaryResult(item.action); }
    catch (error) {document.getElementById("chat-status").textContent=error.message;}
  });
  host.append(link);
}

// Render the deterministic Methods Markdown as DOM, never as executable HTML.
function renderMethodsMarkdown(host, markdown) {
  const body = document.createElement("div"); body.className="summary-methods-body";host.append(body);
  function inline(parent, value) {
    const pattern=/(`[^`]+`|\*\*[^*]+\*\*|\[[^\]]+\]\(https?:\/\/[^\s)]+\))/g;
    let offset=0;
    for (const match of value.matchAll(pattern)) {
      parent.append(document.createTextNode(value.slice(offset,match.index).replaceAll("&#124;","|")));
      const token=match[0];let node;
      if(token.startsWith("`")){node=document.createElement("code");node.textContent=token.slice(1,-1);}
      else if(token.startsWith("**")){node=document.createElement("strong");node.textContent=token.slice(2,-2);}
      else {const parts=token.match(/^\[([^\]]+)\]\((https?:\/\/[^\s)]+)\)$/);node=document.createElement("a");node.textContent=parts[1];node.href=parts[2];node.target="_blank";node.rel="noopener noreferrer";}
      parent.append(node);offset=match.index+token.length;
    }
    parent.append(document.createTextNode(value.slice(offset).replaceAll("&#124;","|")));
  }
  const lines=String(markdown || "").split("\n");let i=0;
  const tableCells=line=>line.trim().replace(/^\|/,'').replace(/\|$/,'').split('|').map(v=>v.trim());
  while(i<lines.length){
    const line=lines[i];if(!line.trim()){i++;continue;}
    if(line.startsWith("```")){
      const language=line.slice(3).trim();const pre=document.createElement("pre");const code=document.createElement("code");code.className=`language-${language}`;
      const block=[];i++;while(i<lines.length && !lines[i].startsWith("```"))block.push(lines[i++]);i++;
      code.textContent=block.join("\n");pre.append(code);body.append(pre);continue;
    }
    if(line.trim().startsWith('|') && /^\s*\|?\s*:?-{3,}/.test(lines[i+1] || "")){
      const wrapper=document.createElement("div");wrapper.className="summary-methods-table-wrap";
      const table=document.createElement("table");const head=document.createElement("thead");const row=document.createElement("tr");
      tableCells(line).forEach(value=>{const cell=document.createElement("th");cell.scope="col";inline(cell,value);row.append(cell);});head.append(row);table.append(head);
      const tbody=document.createElement("tbody");i+=2;
      while(i<lines.length && lines[i].trim().startsWith('|')){
        const row=document.createElement("tr");tableCells(lines[i++]).forEach(value=>{const cell=document.createElement("td");inline(cell,value);row.append(cell);});tbody.append(row);
      }
      table.append(tbody);wrapper.append(table);body.append(wrapper);continue;
    }
    const heading=line.match(/^(#{1,6})\s+(.+)$/);
    if(heading){const node=document.createElement(`h${Math.min(heading[1].length+1,6)}`);inline(node,heading[2]);body.append(node);i++;continue;}
    if(line.startsWith('- ')){
      const list=document.createElement("ul");while(i<lines.length && lines[i].startsWith('- ')){const item=document.createElement("li");inline(item,lines[i++].slice(2));list.append(item);}body.append(list);continue;
    }
    const paragraph=document.createElement("p");const chunk=[lines[i++]];
    while(i<lines.length && lines[i].trim() && !/^(\||#|```|- )/.test(lines[i]))chunk.push(lines[i++]);
    inline(paragraph,chunk.join(' '));body.append(paragraph);
  }
}

function renderBiologySummary(data) {
  const host=document.getElementById("chat-answer"); host.replaceChildren();
  const digest=data.digest || {}; const evidence=new Map((digest.evidence || []).map(e=>[e.id,e]));
  digest.summary_identity=data.source_identity || "";
  digest.interpretation_model=data.model?.name || "configured model";
  const text=(parent,tag,value)=>{const node=document.createElement(tag);node.textContent=value;parent.append(node);return node;};
  const references=(parent,ids)=>{const links=document.createElement("div");links.className="summary-links";parent.append(links);(ids || []).forEach(id=>{if(evidence.has(id))appendSummaryEvidenceLink(links,evidence.get(id));});};
  text(host,"h3","Biological summary");
  text(host,"p",`${digest.species || "Species not recorded"} · ${digest.reference || "Reference not recorded"} · ${digest.observations?.cells?.toLocaleString() || "Unknown number of"} cells · ${digest.analysis_mode}`);
  text(host,"p",digest.section_interpretation?.status === "deferred" ? "Evidence overview computed from saved results. AI biological interpretation loads within the result sections you open." : ["completed","partial"].includes(digest.section_interpretation?.status) ? `Biological section synthesis: ${digest.section_interpretation.model}. Interpretations cite saved native results; numerical evidence and comparisons are defined by code.` : data.interpretation_review?.model_role ? `Biological propositions and evidence links are defined by code. ${data.model.name} selected experimental priorities from the recorded alternatives.` : data.model?.used ? `Interpretation model: ${data.model.name}. Numerical evidence below is computed from saved results.` : "Computed cross-modality synthesis of saved results.");
  const methodsHost=summarySection(host,"Methods",false);
  (digest.methods?.sections || []).forEach(section=>{const part=summarySection(methodsHost,section.title);renderMethodsMarkdown(part,section.text);});
  (digest.methods?.models || []).forEach(model=>{const part=summarySection(methodsHost,model.modality+": model, training datasets and confidence");renderMethodsMarkdown(part,model.methods_text || model.confidence_note);});
  summaryLazySection(host,"Systems-level synthesis",digest,{section:"synthesis"},
    (body,result)=>renderIntegratedBiologyNarrative(body,result.narrative,digest));
  renderExtendedBiologySections(host,digest);
  if(data.interpretation_review?.rejected_sections?.length){
  text(host,"p","Model explanations that exceeded their evidence were omitted or replaced with labelled, code-defined hypotheses.");
    const review=document.createElement("details");host.append(review);text(review,"summary","Interpretation scope review");text(review,"pre",JSON.stringify(data.interpretation_review,null,2));
  }
  text(host,"p",`Recorded covariates: ${Object.keys(digest.observations?.covariates || {}).join(", ") || "none"}. Saved comparisons: ${(digest.comparisons || []).length}.`);
  (digest.synthesis?.design_limits || []).forEach(value=>text(host,"p",value).classList.add("summary-design-limit"));
  const inventory=document.createElement("details");host.append(inventory);text(inventory,"summary","Dataset, covariates, modalities and comparison inventory");
  text(inventory,"pre",JSON.stringify({observations:digest.observations,comparisons:digest.comparisons,
    modality_provenance:digest.modality_provenance,qc:digest.qc,reference_alignment_used:digest.reference_alignment_used},null,2));
  const synthesisHost=summarySection(host,"Computed cross-state evidence");
  (data.overview || []).forEach(row=>{const part=document.createElement("section");part.className="summary-program";synthesisHost.append(part);text(part,"p",row.text);references(part,row.evidence_ids);});
  text(host,"p","Open a biological section to request its AI interpretation. Loading progress appears during literature retrieval and model inference; completed interpretations are reused.");
  const framework=digest.question_framework;
  if(framework){
    text(synthesisHost,"h4","Biological questions evaluated from saved analyses");
    text(synthesisHost,"p","Questions are prioritized by RNA-supported regulator–target–pathway relationships. Agreement between RNA-derived predictions does not count as independent validation.");
    (framework.cross_state_domain_questions || []).forEach(q=>{
      const part=document.createElement("section");part.className="summary-program";synthesisHost.append(part);
      text(part,"h4",`Across cell states: ${q.domain.replaceAll("_"," ")}`);text(part,"p",q.question);
      q.state_processes.forEach(p=>text(part,"p",`${p.state}: ${p.observation}`));
      text(part,"small",q.interpretation);references(part,q.state_processes.map(p=>p.evidence_id));
    });
    (framework.questions || []).slice(0,6).forEach(q=>{
      const part=document.createElement("section");part.className="summary-program";synthesisHost.append(part);
      text(part,"h4",`${q.state}: ${q.domain_name}`);text(part,"p",q.question);
      text(part,"p",q.observation);text(part,"p",`Distinguishing experiment: ${q.validation}`);
      references(part,[q.pathway_evidence_id,...q.RNA_anchor_ids]);
    });
    const ledger=document.createElement("details");synthesisHost.append(ledger);text(ledger,"summary","Full question ledger, comparison coverage and competing explanations");text(ledger,"pre",JSON.stringify(framework,null,2));
  }
  const programs=document.createElement("details");host.append(programs);text(programs,"summary","All state programs, directional counts and cell composition");text(programs,"pre",JSON.stringify(digest.synthesis || {},null,2));
  const patterns=document.createElement("details");host.append(patterns);text(patterns,"summary","Compare transcript and predicted-feature changes across all states");
  text(patterns,"p","Counts refer to saved features with FDR ≤ 0.05, not pathway activity or independent biological replication. Cell fractions describe retained cells within each annotated library. No saved call is not evidence of no effect.");
  const table=document.createElement("table");table.className="summary-patterns";patterns.append(table);
  const head=document.createElement("thead");table.append(head);const hr=document.createElement("tr");head.append(hr);
  const mods=(digest.modalities || []).filter(m=>m!=="cell_communication");
  ["State / comparison","Cell fractions",...mods.map(m=>modalityDefinition(m).label || m)].forEach(v=>text(hr,"th",v));
  const body=document.createElement("tbody");table.append(body);
  (digest.synthesis?.programs || []).forEach(p=>{
    const row=document.createElement("tr");body.append(row);text(row,"td",`${p.state} · ${p.comparison}`);
    text(row,"td",p.composition.map(c=>`${c.value}: ${c.percent_within_value}% (${c.cells.toLocaleString()} cells)`).join("; ") || "Not recorded");
    mods.forEach(m=>{const d=p.direction_counts[m]?.counts;text(row,"td",d ? `${d.up || 0} ↑ / ${d.down || 0} ↓` : "No saved call");});
  });
  const hypothesesHost=summarySection(host,"Top hypotheses by modality");
  (digest.modalities || []).forEach(mod=>{
    const part=summaryLazySection(hypothesesHost,mod === "cell_communication" ? "Cell communication" : modalityDefinition(mod).label || mod,
      digest,{section:"synthesis",source_id:mod},(body,result)=>renderIntegratedBiologyNarrative(body,result.narrative,digest));
    part.className="biology-summary-section summary-modality";
    const candidates=summarySection(part,"Computed candidate evidence");
    const hypotheses=(data.hypotheses || []).filter(h=>h.modality===mod);
    if (!hypotheses.length) text(candidates,"p","No feature-specific hypothesis can be supported by the saved results for this modality. See evidence coverage below.");
    hypotheses.forEach(h=>{text(candidates,"h4",h.title);text(candidates,"p",h.rationale);if(h.priority_alternative)text(candidates,"p",`Priority explanation to distinguish: ${h.priority_alternative}`);text(candidates,"p",`Proposed validation: ${h.validation}`);text(candidates,"small",h.origin);references(candidates,h.evidence_ids);});
  });
  const details=document.createElement("details");host.append(details);text(details,"summary","Computed supporting evidence");
  (digest.evidence || []).forEach(item=>{
    const part=document.createElement("details"); details.append(part);text(part,"summary",`${item.id} · ${item.title}`);
    text(part,"pre",JSON.stringify(item.facts,null,2));references(part,[item.id]);
  });
  const background=document.createElement("details");host.append(background);text(background,"summary","Cell-state biology and literature sources");
  text(background,"p",digest.cell_state_biology?.scope || "No stored background available.");
  (digest.cell_state_biology?.matched || []).forEach(item=>{
    text(background,"h4",item.state);
    for (const [name,value] of Object.entries(item.card.facts || {})) text(background,"p",`${name.replaceAll("_"," ")}: ${value.excerpt}${value.truncated ? " [source excerpt]" : ""}`);
    const urls=[item.card.url,...(item.card.literature || []),...(item.card.marker_publications || []).filter(p=>String(p.species).toLowerCase()===String(digest.species).toLowerCase()).map(p=>p.dataset_publication)];
    for (const href of [...new Set(urls)]) {
      if (!/^https:\/\/(www\.lungmap\.net|doi\.org|pubmed\.ncbi\.nlm\.nih\.gov|www\.nature\.com)\//.test(href)) continue;
      const link=document.createElement("a");link.href=href;link.textContent=href;link.target="_blank";link.rel="noopener noreferrer";link.className="summary-evidence-link";background.append(link);
    }
  });
  if ((digest.cell_state_biology?.unmatched || []).length) text(background,"p",`States retained without an exact CellCards background match: ${digest.cell_state_biology.unmatched.join(", ")}.`);
  const limitsHost=summarySection(host,"Evidence coverage and interpretation limits");
  const list=document.createElement("ul");limitsHost.append(list);
  [...(digest.coverage || []),...(data.caveats || [])].forEach(value=>text(list,"li",value));
}

async function openSummaryResult(action) {
  if (action.view === "differential") {
    if (!(await selectCompletedDifferential(action.run_id))) throw new Error("The saved comparison could not be opened.");
    const select=document.getElementById("differential-viz-mode");
    select.value=[...select.options].some(o=>o.value===action.mode) ? action.mode : "volcano";
    currentDifferentialPopulation=action.state || "";
    // GO-Elite stores directional gene lists as STATE__up/down; the explorer
    // selects their parent state and displays both directional lists together.
    if (select.value === "go") {
      const choices=differentialPopulationsForMode(currentDifferentialState,"go");
      const parent=currentDifferentialPopulation.replace(/__(up|down)$/," ").trim();
      if (!choices.includes(currentDifferentialPopulation) && choices.includes(parent)) currentDifferentialPopulation=parent;
    }
    syncDifferentialPopulationSelect(currentDifferentialState);
    currentDifferentialGeneFilter=action.feature || "";
    const filter=differentialGeneFilterInput();if(filter)filter.value=currentDifferentialGeneFilter;
    setExplorerTab("differential");await loadDifferentialVisualization();return;
  }
  setResultMode("baseline"); setExplorerTab("explore");
  const panel="viz1"; const modality=document.getElementById(panelElementId(panel,"modality"));
  modality.value=action.modality || "rna";
  updateExpressionModeOptions();
  const mode=document.getElementById(panelElementId(panel,"mode"));
  mode.value=action.mode || "expression_umap";
  if (!mode.value) throw new Error("The supporting visualization is not available for this saved result.");
  updateExpressionModeOptions();
  // Evidence describes the saved job, not a previous panel's display subset.
  for (const index of [1,2]) {
    const values=document.getElementById(panelElementId(panel,`filter${index}-values`));
    if(values)values.value="";
  }
  updatePanelFeatureInput(panel,{value:action.feature || ""});
  const population=document.getElementById(panelElementId(panel,"marker-population"));
  if (population && action.state) population.value=action.state;
  const grn=document.getElementById(panelElementId(panel,"grn-genes"));
  if (grn && action.feature) grn.value=action.feature.split(/->|→|\|/).join(",");
  const grnState=document.getElementById(panelElementId(panel,"grn-cellstate"));
  if(grnState && action.state)grnState.value=action.state;
  if (action.state && ["expression_umap","violin"].includes(action.mode)) {
    const field=document.getElementById(panelElementId(panel,"filter1-field"));
    field.value=action.layer || activeAnalysisLayer; field.dispatchEvent(new Event("change"));
    const values=document.getElementById(panelElementId(panel,"filter1-values"));if(values)values.value=action.state;
  }
  await loadVisualizationPanel(panel);
}

async function restoreSummaryResultLink() {
  const params=new URLSearchParams(window.location.search);
  if (!params.get("summary_view")) return;
  const action={};
  for (const key of ["view","mode","modality","layer","state","run_id","feature"]) action[key]=params.get(`summary_${key}`) || "";
  try {await openSummaryResult(action);}
  catch(error){document.getElementById("chat-status").textContent=error.message;setExplorerTab("chat");}
}

function summarySection(parent,title,open=false) {
  const details=document.createElement("details");details.className="biology-summary-section";details.open=open;
  const label=document.createElement("summary");label.textContent=title;details.append(label);parent.append(details);return details;
}
function summaryText(parent,tag,value) {const node=document.createElement(tag);node.textContent=value ?? "";parent.append(node);return node;}
function summaryCitation(parent,title,url) {
  let parsed;try {parsed=new URL(url);}catch{return;}
  if(parsed.protocol!=="https:")return;
  const a=document.createElement("a");a.href=parsed.href;a.textContent=title || url;a.target="_blank";a.rel="noopener noreferrer";parent.append(a);
}
async function summaryPoll(path,signal,onProgress) {
  for (;;) {
    const response=await fetch(apiPath(path),{method:"POST",signal});const data=await response.json();
    if(!response.ok)throw new Error(data.detail || data.error || "Request failed ("+response.status+")");
    if(response.status!==202)return data;
    onProgress?.(data);
    await new Promise((resolve,reject)=>{const abort=()=>{clearTimeout(timer);reject(new DOMException("Aborted","AbortError"));};
      const timer=setTimeout(()=>{signal?.removeEventListener("abort",abort);resolve();},1000);
      if(signal?.aborted)abort();else signal?.addEventListener("abort",abort,{once:true});});
  }
}
function summaryLazySection(parent,title,digest,params,render) {
  const panel=summarySection(parent,title);
  const body=summaryText(panel,"div","");
  const jobId=getResultsJobId(),request=chatRequest;
  let pending=false,loaded=false;
  const load=async()=>{
    if(!panel.open || pending || loaded)return;
    pending=true;body.replaceChildren();panel.setAttribute("aria-busy","true");
    const status=summaryText(body,"p","Loading biological interpretation…");status.className="summary-lazy-loading";status.setAttribute("role","status");
    const controller=new AbortController();
    const current=()=>panel.isConnected && jobId===getResultsJobId() && request===chatRequest;
    try {
      const query=new URLSearchParams({...params,expected_identity:digest.summary_identity || ""});
      const result=await summaryPoll("/api/jobs/"+encodeURIComponent(jobId)+"/chat-summary-section?"+query,controller.signal,progress=>{
        if(!current()){controller.abort();return;}
        status.textContent=(progress.detail || "Loading biological interpretation…")+(Number.isFinite(progress.elapsed_seconds) ? ` (${Math.round(progress.elapsed_seconds)} s elapsed)` : "");
      });
      if(!current())return;
      body.replaceChildren();render(body,result);loaded=true;
    } catch(error) {
      if(error.name!=="AbortError" && current()){
        body.replaceChildren();summaryText(body,"p",error.message);
        const retry=summaryText(body,"button","Retry");retry.type="button";retry.className="ghost-btn";
        retry.onclick=load;
      }
    } finally {pending=false;panel.removeAttribute("aria-busy");}
  };
  panel.addEventListener("toggle",event=>{if(event.target===panel)load();});
  return panel;
}
function summaryInterpret(parent,params) {
  const button=summaryText(parent,"button","Interpret");button.type="button";button.className="ghost-btn";
  let host=null;
  button.onclick=async()=>{
    if(!host)host=summarySection(parent,"Interpretation",true);host.replaceChildren();summaryText(host,"summary","Interpretation");
    button.disabled=true;summaryText(host,"p","Reading this saved network/pathway…");
    const jobId=getResultsJobId(),request=chatRequest;
    chatController?.abort();const controller=new AbortController();chatController=controller;
    try {
      const data=await summaryPoll("/api/jobs/"+encodeURIComponent(jobId)+"/chat-interpret?"+new URLSearchParams(params),controller.signal);
      if(jobId!==getResultsJobId() || request!==chatRequest)return;
      host.replaceChildren();summaryText(host,"summary","Interpretation");summaryText(host,"p",data.interpretation);
      (data.hubs || []).forEach(h=>{summaryText(host,"h4",h.factor+": "+h.n_targets+" targets");summaryText(host,"p",h.targets.join(", "));summaryText(host,"p",h.enrichment?.note || h.enrichment?.error);(h.enrichment?.terms || []).forEach(t=>{summaryText(host,"p",t.name+" · FDR "+t.q_fdr_bh);if(/^GO:\d+$/.test(t.id || ""))summaryCitation(host,t.id,"https://amigo.geneontology.org/amigo/term/"+t.id);else if(t.url?.trim())summaryCitation(host,t.source,t.url);});});
      if(data.RNA_support)summaryText(host,"pre",JSON.stringify(data.RNA_support,null,2));
    }catch(e){if(e.name!=="AbortError")summaryText(host,"p",e.message);}finally{button.disabled=false;if(chatController===controller)chatController=null;}
  };
}
function summarySectionInference(host,digest,key) {
  const sources=digest.deferred_sections?.[key] || [];
  if(!sources.length){
    summaryText(host,"p","AI interpretation is unavailable here because no supported result source is recorded for this section. No model request was made.");
    return null;
  }
  const block=summaryText(host,"div","");block.className="summary-section-inference";
  summaryText(block,"h4","AI biological interpretation");
  const label=summaryText(block,"label","Result to interpret ");
  const select=document.createElement("select");select.setAttribute("aria-label","Result to interpret");label.append(select);
  sources.forEach(source=>{const option=document.createElement("option");option.value=source.source_id;option.textContent=source.state+" · "+source.title;select.append(option);});
  select.value=(sources.find(source=>!source.state.startsWith("coreg_")) || sources[0]).source_id;
  const body=summaryText(block,"div","");
  const jobId=getResultsJobId(),request=chatRequest,cache=new Map();
  let controller=null,pendingId="",generation=0;
  const load=async()=>{
    if(!host.open || pendingId===select.value)return;
    const id=select.value,version=++generation;
    controller?.abort();controller=new AbortController();const activeController=controller;
    const current=()=>host.isConnected && jobId===getResultsJobId() && request===chatRequest && version===generation;
    const render=result=>{body.replaceChildren();appendBiologicalSectionSynthesis(body,{...digest,section_interpretation:result.review},key);summaryText(body,"small","AI interpretation · "+(result.review?.model || digest.interpretation_model));};
    if(cache.has(id)){pendingId="";block.removeAttribute("aria-busy");render(cache.get(id));return;}
    pendingId=id;body.replaceChildren();block.setAttribute("aria-busy","true");
    const status=summaryText(body,"p","Generating AI biological interpretation…");status.className="summary-lazy-loading";status.setAttribute("role","status");
    try {
      const query=new URLSearchParams({section:key,source_id:id,expected_identity:digest.summary_identity || ""});
      const result=await summaryPoll("/api/jobs/"+encodeURIComponent(jobId)+"/chat-summary-section?"+query,activeController.signal,progress=>{
        if(!current()){activeController.abort();return;}
        status.textContent=(progress.detail || "Generating AI biological interpretation…")+(progress.elapsed_seconds!=null ? " ("+Math.round(progress.elapsed_seconds)+" s elapsed)" : "");
      });
      if(!current())return;
      cache.set(id,result);render(result);
    } catch(error) {
      if(error.name!=="AbortError" && current()){
        body.replaceChildren();summaryText(body,"p",error.message);
        const retry=summaryText(body,"button","Retry AI interpretation");retry.type="button";retry.className="ghost-btn";retry.onclick=load;
      }
    } finally {if(version===generation){pendingId="";block.removeAttribute("aria-busy");}}
  };
  host.addEventListener("toggle",event=>{if(event.target===host && host.open)load();});
  select.addEventListener("change",load);
  return sourceId=>{if(!sources.some(source=>source.source_id===sourceId))return;select.value=sourceId;load();};
}
function appendBiologicalSectionSynthesis(host,digest,key) {
  const review=digest.section_interpretation || {};
  if(review.status === "deferred"){
    return summarySectionInference(host,digest,key);
  }
  const rows=review.sections?.[key] || [];
  if(!rows.length){
    summaryText(host,"p",review.message || (review.status === "rejected" ? "The model interpretation did not pass the evidence checks. Saved results remain available below." : "No supported biological interpretation was returned for this result."));
    return;
  }
  summaryText(host,"h4","Biological systems interpretation");
  const used=[...new Set(rows.flatMap(row=>row.source_ids || []))];
  used.forEach(id=>{
    const source=review.sources?.[id];if(!source)return;
    if(source.tf_activity_status)summaryText(host,"p",source.tf_activity_status);
    let observation="";
    if(key === "grn"){
      const hub=source.hubs?.[0];if(hub)observation=`${source.state}: predicted hub ${hub.factor}; retained target RNA calls include ${hub.target_RNA_up} higher and ${hub.target_RNA_down} lower features. `+(hub.saved_pathway_overlaps?.length ? `Target overlaps: ${hub.saved_pathway_overlaps.slice(0,3).map(p=>p.term).join("; ")}.` : "");
    } else if(key === "pathways"){
      observation=`${source.state}: ${source.facts?.term_name || source.feature} enrichment`+(source.direction ? ` in the ${source.direction === "up" ? "higher" : source.direction === "down" ? "lower" : source.direction} RNA gene list.` : ".");
    } else if(key === "multimodal_pathways"){
      observation=`${source.state}: RNA and predicted molecular features mapped to ${source.name}.`;
    } else if(key === "communication"){
      const f=source.facts || {};observation=`${f.sender_state} → ${f.receiver_state}: ${f.ligand} → ${f.receptor} expression-compatibility score is ${(f.delta_score || 0)>0 ? "higher" : (f.delta_score || 0)<0 ? "lower" : "unchanged"} in the case library.`+(f.test_applied ? "" : " This is a descriptive contrast; no replicate-level test was applied.");
    }
    if(observation)summaryText(host,"p",observation).className="summary-source-observation";
  });
  rows.forEach(row=>{
    if(row.state)summaryText(host,"h5",row.state);
    summaryText(host,"p",row.text);
    (row.functional_checks || []).forEach(check=>summaryText(host,"p","Functional test to distinguish the hypothesis: "+check.functional_readout+" Include cell-identity controls and independent biological donors."));
    (row.source_ids || []).forEach(id=>{
      const source=review.sources?.[id];if(!source)return;
      if(key === "multimodal_pathways"){
        const link=summaryText(host,"button",source.state+" · "+source.name);link.className="ghost-btn";
        link.onclick=()=>openCrossPathway({id:source.id,name:source.name},{jobId:getResultsJobId(),contrast:source.run_id,cell_state:source.state,modality:source.modality,source:"differential"});return;
      }
      const nativeEvidence=(digest.evidence || []).find(e=>e.id === source.evidence_id || e.id === source.id);
      const action=nativeEvidence?.action || {view:"differential",mode:key==="grn" ? "integrated_network" : "go",run_id:source.run_id,state:source.state,layer:source.layer,modality:"rna"};
      appendSummaryEvidenceLink(host,{id,title:source.state+" · "+(source.comparison || source.title || "saved result"),action,layer:source.layer});
    });
  });
  summaryText(host,"small","Model interpretation of saved results; proposed biological consequences require experimental validation.");
}
function renderIntegratedBiologyNarrative(host,result,digest) {
  if(!result){summaryText(host,"p","No model interpretation was returned. Reopen or retry this section.");return;}
  if(result.message)summaryText(host,"p",result.message);
  if(result.model)summaryText(host,"small",`AI biological interpretation · ${result.model}`);
  const evidence=new Map((digest.evidence || []).map(e=>[e.id,e]));
  (result.sections || []).forEach(row=>{
    const part=document.createElement("section");part.className="summary-program";host.append(part);
    summaryText(part,"h4",row.kind === "hypothesis" ? "Testable biological hypothesis" : row.kind === "literature" ? "Literature context" : "Biological synthesis");
    const sources=(row.source_ids || []).map(id=>result.sources?.[id]).filter(Boolean);
    summaryText(part,"small",[...new Set(sources.map(s=>`${s.state} · ${s.comparison} · ${s.layer}`))].join("; "));
    summaryText(part,"p",row.text);
    if(row.alternative)summaryText(part,"p",`Alternative explanation: ${row.alternative}`);
    if(row.experiment)summaryText(part,"p",`Distinguishing experiment: ${row.experiment}`);
    const supporting=summarySection(part,"Supporting saved results");
    const links=summaryText(supporting,"div","");links.className="summary-links";
    [...new Set(sources.flatMap(s=>s.evidence_ids || []))].forEach(id=>{if(evidence.has(id))appendSummaryEvidenceLink(links,evidence.get(id));});
    (row.citation_ids || []).forEach(id=>{const paper=result.citations?.[id];if(paper){
      const citation=summaryText(part,"p","");summaryCitation(citation,paper.title,paper.url);
      summaryText(citation,"small",`${paper.journal || ""} · ${paper.year || ""} · ${paper.evidence_scope || "related literature"}`);
    }});
  });
  if(result.coverage)summaryText(host,"small",`${result.coverage.prioritized_state_comparisons} prioritized state/comparisons of ${result.coverage.available_state_comparisons}. ${result.coverage.note}`);
  if(result.rejected_sections?.length){const audit=summarySection(host,"Interpretation evidence checks");
    summaryText(audit,"p","Some model passages failed evidence checks and were not presented as biological conclusions.");
    result.rejected_sections.forEach(row=>summaryText(audit,"p",row.reason));}
}
function renderSummaryLiterature(host,literature) {
  const known=summarySection(host,"Verified known biology");summaryText(known,"p",literature.verification_note);
  if(!(literature.verified_known_biology || []).length)summaryText(known,"p","No exact disease/cell-state directional claim is certified from retrieved titles alone. Related publications below remain candidates for verification.");
  (literature.verified_known_biology || []).forEach(r=>{const part=summarySection(known,r.feature+" · "+r.state+" · "+r.comparison);
    summaryText(part,"p",r.observation);r.verification_sources.forEach(s=>{summaryText(part,"p",s.claim);summaryText(part,"blockquote",s.evidence_excerpt);summaryCitation(part,"Reviewed primary source",s.citation_url);summaryText(part,"small","Claim reviewed by "+s.reviewed_by+" on "+s.reviewed_at);});});
  (literature.literature_candidates || []).forEach(r=>{const part=summarySection(known,r.feature+" · "+r.state+" · "+r.comparison);
    r.literature.papers.forEach(p=>{summaryCitation(part,p.title,p.url);summaryText(part,"small",p.journal+" · "+p.year);});
    (r.literature.searches || []).forEach(q=>summaryCitation(part,q.scope+" · "+q.count+" results",q.url));});
  const predictions=summarySection(host,"Novel predictions");summaryText(predictions,"p","Testable predictions from this dataset; novelty remains unconfirmed. A missing publication or failed search is not evidence of novelty.");
  (literature.novel_predictions || []).forEach(r=>{const part=summarySection(predictions,r.modality+" · "+r.feature+" · "+r.state+" · "+r.comparison);
    summaryText(part,"p",r.observation);summaryText(part,"p",r.literature.note);if(r.literature.search_url)summaryCitation(part,"Literature search",r.literature.search_url);});
}
function renderExtendedBiologySections(host,digest) {
  const grn=summarySection(host,"Gene Regulatory Networks");
  const chooseGrnSource=appendBiologicalSectionSynthesis(grn,digest,"grn");
  summaryText(grn,"p",(digest.regulatory_review?.states_examined || 0)+" state/comparison combinations examined. "+(digest.regulatory_review?.scope || ""));
  const reviewMethod=(digest.regulatory_review?.rows || []).find(r=>r.method)?.method;
  if(reviewMethod)summaryText(grn,"p",`The hub review uses up to ${reviewMethod.target_limit} displayed targets per state (gene fold ${reviewMethod.gene_fold}, edge fold ${reviewMethod.edge_fold}, FDR ${reviewMethod.max_fdr}, TF expression floor ${reviewMethod.TF_expression_floor}). The linked interactive network can display additional targets. `+(digest.regulatory_review?.selection || ""));
  (digest.regulatory_review?.rows || []).forEach(r=>{
    const part=summarySection(grn,r.state+" · "+r.comparison+" · "+(r.n_edges || 0)+" retained edges");
    summaryText(part,"p",r.interpretation);
    if(r.tf_activity_status)summaryText(part,"p",r.tf_activity_status);
    const source=(digest.deferred_sections?.grn || []).find(source=>source.state===r.state && source.run_id===r.run_id);
    if(source && chooseGrnSource)part.addEventListener("toggle",event=>{if(event.target===part && part.open)chooseGrnSource(source.source_id);});
    r.hubs.forEach(h=>{summaryText(part,"h4",h.factor+" · "+h.n_targets+" targets");
      summaryText(part,"p","Target RNA: "+h.target_RNA_up+" higher, "+h.target_RNA_down+" lower. Predicted TF activity: "+(h.TF_log2fc ?? "no saved call")+" log2 change; FDR "+(h.TF_fdr ?? "not recorded")+".");
      summaryText(part,"p","Targets: "+h.targets.join(", "));h.saved_pathway_overlaps.forEach(p=>summaryText(part,"p",p.term+": "+p.genes.join(", ")+" · saved enrichment FDR "+p.fdr));});
    if(r.status==="completed" && r.hubs.length)summaryInterpret(part,{kind:"network",run_id:r.run_id,cell_state:r.state});
    if(r.hubs.length){const open=summaryText(part,"button","Open regulatory network");open.className="ghost-btn";open.onclick=()=>openSummaryResult({view:"differential",mode:"integrated_network",run_id:r.run_id,state:r.state,layer:r.layer,modality:"rna"});}

  });
  const paths=summarySection(host,"Gene Set Enrichment and pathways");
  const choosePathwaySource=appendBiologicalSectionSynthesis(paths,digest,"pathways");
  (digest.evidence || []).filter(e=>e.kind==="pathway").forEach(e=>{
    const part=summarySection(paths,e.title);
    const source=(digest.deferred_sections?.pathways || []).find(source=>source.evidence_id===e.id);
    if(source && choosePathwaySource)part.addEventListener("toggle",event=>{if(event.target===part && part.open)choosePathwaySource(source.source_id);});
    summaryText(part,"p",e.state+" · FDR "+e.facts.fdr+" · "+(e.facts.namespace || "recorded gene set"));
    summaryText(part,"p","Overlapping genes: "+(e.facts.overlap_genes || "not retained"));appendSummaryEvidenceLink(part,e);
    summaryInterpret(part,{kind:"pathway",run_id:e.run_id,cell_state:e.state,feature:e.facts.term_name || ""});
  });
  const maps=summarySection(paths,"Multimodal pathway diagrams");
  appendBiologicalSectionSynthesis(maps,digest,"multimodal_pathways");
  summaryText(maps,"p",digest.integrated_pathway_review?.method);
  summaryText(maps,"p","RNA calls and predicted lipid/metabolite features are overlaid separately. Predicted nodes are not direct molecular measurements; diagram coverage does not establish pathway activation or flux.");
  const coverage=summarySection(maps,"All cell states and pathway coverage");summaryText(coverage,"pre",JSON.stringify(digest.integrated_pathway_review?.coverage || [],null,2));
  (digest.integrated_pathway_review?.rows || []).forEach(r=>{
    const part=summarySection(maps,r.name+" · "+r.state+" · "+r.comparison);
    summaryText(part,"p",r.interpretation);
    summaryCitation(part,"Published pathway diagram · "+r.id,"https://www.wikipathways.org/pathways/"+r.id+".html");
    summaryInterpret(part,{kind:"pathway_diagram",run_id:r.run_id,cell_state:r.state,feature:r.id,modality:r.modality});
    const open=summaryText(part,"button","Open pathway");open.className="ghost-btn";
    open.onclick=()=>openCrossPathway({id:r.id,name:r.name},{jobId:getResultsJobId(),contrast:r.run_id,cell_state:r.state,modality:r.modality,source:"differential"});
  });
  const missing=digest.missing_reference_states;
  if(missing?.applicable){
    const part=summarySection(host,"Missing novel cell states in the reference");summaryText(part,"p",missing.interpretation || missing.status);
    summaryText(part,"p",missing.recommendation);summaryText(part,"pre",JSON.stringify(missing.criteria || {},null,2));
    (missing.rows || []).filter(r=>r.candidate).forEach(r=>{const row=summarySection(part,r.cluster+" · "+Object.keys(r.names).join(" / ")+" · "+r.cells.toLocaleString()+" cells");
      summaryText(row,"p",(100*r.unassigned_fraction).toFixed(1)+"% unassigned within this cluster; "+(100*r.share_of_all_unassigned).toFixed(1)+"% of all unassigned cells. "+(r.concentrated ? "Concentrated candidate." : "Distributed reference gap; does not meet concentration criterion."));
      summaryText(row,"pre",JSON.stringify(r.supervised_assignments,null,2));});
    const all=summarySection(part,"All clusters, including those that do not meet the criteria");summaryText(all,"pre",JSON.stringify(missing.rows || [],null,2));
  }
  if(digest.literature_review?.status === "deferred"){
    summaryLazySection(host,"Literature checks: verified biology and novel predictions",digest,{section:"literature"},
      (body,result)=>{renderIntegratedBiologyNarrative(body,result.narrative,digest);renderSummaryLiterature(body,result.review || {});});
  }else renderSummaryLiterature(host,digest.literature_review || {});
  const drugs=summarySection(host,"Drug signature reversal and mimicry");summaryText(drugs,"p","Screen a completed RNA comparison with native Discover DrugMatch. Source-signature context and registry/trial Interpret are available in Chat.");
  (digest.comparisons || []).filter(c=>c.modality==="rna").forEach(c=>{
    const states=Object.keys(digest.observations?.layers?.[c.config.population_col]?.counts || {});
    const select=document.createElement("select");states.forEach(state=>{const o=document.createElement("option");o.value=state;o.textContent=state;select.append(o);});drugs.append(select);
    ["opposing","mimicking"].forEach(tail=>{const b=summaryText(drugs,"button",(tail==="opposing" ? "Reverse" : "Mimic")+" · "+c.comparison);b.className="ghost-btn";b.onclick=()=>renderDrugChat({kind:"drug_match_pending",query:{run_id:c.id,cell_state:select.value,tail,gene_space:"all"}});});
  });
}
function renderDrugChat(data) {
  const host=document.getElementById("chat-answer");host.replaceChildren();document.getElementById("chat-views")?.classList.add("hidden");
  summaryText(host,"h3","DrugMatch / iLINCS signature matching");summaryText(host,"p",data.answer);
  if(data.kind==="drug_match_choices"){
    (data.choices || []).forEach(c=>{const part=summarySection(host,c.comparison,true);const select=document.createElement("select");c.states.forEach(s=>{const o=document.createElement("option");o.value=s;o.textContent=s;select.append(o);});part.append(select);
      const b=summaryText(part,"button","Run DrugMatch");b.className="ghost-btn";b.onclick=()=>loadDrugChat({run_id:c.id,cell_state:select.value,tail:data.tail,gene_space:data.gene_space});});return;
  }
  if(data.kind==="drug_match_pending"){loadDrugChat(data.query);return;}
  const query={run_id:data.run_id,cell_state:data.cell_state,tail:data.tail,gene_space:data.gene_space,offset:data.offset,limit:data.limit,compound:data.compound_search || ""};
  const controls=document.createElement("div");controls.className="drug-chat-controls";host.append(controls);
  for(const [key,values] of [["tail",["opposing","mimicking"]],["gene_space",["all","measured"]]]){const select=document.createElement("select");
    values.forEach(v=>{const o=document.createElement("option");o.value=v;o.textContent=key==="gene_space" ? (v==="measured" ? "Measured genes (iLINCS space)" : "Measured and inferred genes") : v;select.append(o);});
    select.value=query[key];controls.append(select);select.onchange=()=>loadDrugChat({...query,[key]:select.value,offset:0});}
  const search=document.createElement("input");search.placeholder="Find a compound";search.value=query.compound;controls.append(search);const find=summaryText(controls,"button","Find");find.onclick=()=>loadDrugChat({...query,compound:search.value,offset:0});
  const wrap=document.createElement("div");wrap.className="drug-table-scroll";host.append(wrap);const table=document.createElement("table");table.className="summary-patterns drug-chat-table";wrap.append(table);
  const columns=["rank_in_tail","compound","rho","n_shared","n_opposite_direction","n_same_direction","signature_reversal_percentile","cell_line","experimental_species","dose","time","source_signature_id","source_url"];
  const head=table.createTHead().insertRow();columns.forEach(k=>summaryText(head,"th",k.replaceAll("_"," ")));
  const body=table.createTBody();data.rows.forEach(r=>{const row=body.insertRow();columns.forEach(k=>{const td=row.insertCell();if(k==="source_url")summaryCitation(td,"Source",r[k]);else td.textContent=formatChatCell(r[k]);});});
  summaryText(host,"p",data.n_scored.toLocaleString()+" source signatures scored; "+data.n_in_tail.toLocaleString()+" in this tail. No inferential p-value or FDR is assigned to matching.");
  for(const [label,offset] of [["Previous",Math.max(0,data.offset-data.limit)],["Next",data.offset+data.limit]]){const b=summaryText(controls,"button",label);b.disabled=label==="Previous" ? data.offset===0 : offset>=data.n_matched;b.onclick=()=>loadDrugChat({...query,offset});}
  const interpret=summaryText(controls,"button","Interpret");interpret.className="ghost-btn";
  const facts=summarySection(host,"Compound interpretation, disease-specific trials and citations");
  interpret.onclick=async()=>{facts.open=true;facts.replaceChildren();summaryText(facts,"summary","Compound interpretation");summaryText(facts,"p","Retrieving native Discover registry and disease-specific trial facts…");interpret.disabled=true;
    const jobId=getResultsJobId(),request=chatRequest;
    chatController?.abort();const controller=new AbortController();chatController=controller;
    try {const r=await summaryPoll("/api/jobs/"+jobId+"/chat-drugs?"+new URLSearchParams({...query,interpret:"true"}),controller.signal);
      if(jobId!==getResultsJobId() || request!==chatRequest)return;
      facts.replaceChildren();summaryText(facts,"summary","Compound interpretation");summaryText(facts,"p",r.interpretation);summaryText(facts,"p","Disease query: "+r.disease_query);
      r.compounds.forEach(c=>{const part=summarySection(facts,c.compound+" · rank "+c.rank+" · rho "+c.rho,true);summaryText(part,"p",c.summary);
        const record=summarySection(part,"Registry and trial evidence");summaryText(record,"pre",JSON.stringify(c.facts,null,2));
        (c.facts.trials?.in_condition || []).forEach(t=>summaryCitation(part,t.nct+" · "+t.title+" · "+t.status,"https://clinicaltrials.gov/study/"+t.nct));
        Object.values(c.facts.pubmed?.themes || {}).forEach(t=>summaryCitation(part,"PubMed literature",t.url));if(c.facts.trials?.condition_url)summaryCitation(part,"Disease-specific trial search",c.facts.trials.condition_url);if(c.facts.trials?.url)summaryCitation(part,"All registered trials for this compound",c.facts.trials.url);});
    }catch(e){if(e.name!=="AbortError")summaryText(facts,"p",e.message);}finally{interpret.disabled=false;if(chatController===controller)chatController=null;}
  };
  const provenance=summarySection(host,"Signature selection, source coverage and methods");summaryText(provenance,"pre",JSON.stringify({...data,rows:undefined},null,2));
}
async function loadDrugChat(query) {
  const jobId=getResultsJobId(),request=++chatRequest;chatController?.abort();const controller=new AbortController();chatController=controller;
  const status=document.getElementById("chat-status");status.textContent="Scoring native Discover source signatures…";
  try {const data=await summaryPoll("/api/jobs/"+encodeURIComponent(jobId)+"/chat-drugs?"+new URLSearchParams(query),controller.signal);if(jobId!==getResultsJobId() || request!==chatRequest)return;renderDrugChat(data);status.textContent="";}
  catch(e){if(e.name!=="AbortError" && jobId===getResultsJobId() && request===chatRequest)status.textContent=e.message;}
  finally{if(chatController===controller)chatController=null;}
}
