// Computation state is independent of the currently displayed GPU geometry.
export function stageOutcome(stage, phase, activePanel, panel) {
  if (stage) return stage.status;
  if (phase === "running") return activePanel === panel ? "running" : "queued";
  if (phase === "cancelled") return "cancelled";
  if (phase === "failed" || phase === "finished") return "not run";
  return "idle";
}

export function collectDiagnostics(stages, renderErrors, replay, replayIssue, runError, viewportFailure) {
  const rows = [];
  for (const [panel, stage] of stages.entries()) {
    for (const message of stage?.notes ?? []) rows.push({panel, kind:"Stage note", message});
    for (const candidate of stage?.screw_candidates ?? []) {
      rows.push({panel, kind:"Screw hypothesis", label:"Measured screw carrier",
        message:"Bounded carrier fit; shared native trim construction pending",
        sources:candidate.sources, inputPolygons:candidate.input_polygons, parameters:candidate.parameters});
    }
    // Rank mesh failures by affected input coverage, not arbitrary region
    // order. A single large failed carrier can dwarf hundreds of tiny ones.
    const failed = (stage?.groups ?? []).filter(group => group.diagnostic);
    if (panel === 2) failed.sort((a,b) => (b.input_polygons ?? 0) - (a.input_polygons ?? 0));
    for (const group of failed) {
      rows.push({panel, kind:"Region", message:group.diagnostic,
        label:group.label, sources:group.sources, group:group.id, inputPolygons:group.input_polygons});
    }
    if (renderErrors[panel]) rows.push({panel, kind:"GPU upload", message:renderErrors[panel]});
  }
  for (const message of replay?.notes ?? []) rows.push({panel:3, kind:"Replay note", message});
  for (const group of replay?.groups ?? []) {
    if (group.diagnostic) rows.push({panel:3, kind:"Region", message:group.diagnostic,
      label:group.label, sources:group.sources, group:group.id});
  }
  if (replayIssue) rows.push({panel:3, kind:"Replay", message:replayIssue});
  if (runError) rows.push({panel:4, kind:"Worker", message:runError});
  if (viewportFailure) rows.push({panel:5, kind:"GPU device", message:viewportFailure});
  return rows;
}

export function filterDiagnostics(rows, panel, query) {
  const needle = query.trim().toLowerCase();
  return rows.filter(row => (panel === "all" || row.panel === Number(panel)) &&
    (!needle || [row.kind, row.message, row.label].some(value => value?.toLowerCase().includes(needle)) ||
      row.sources?.some(value => value.toLowerCase().includes(needle))));
}

export function executionSummary(stages, phase, activePanel, runError, replayIssue) {
  return {phase, stages:stages.map((stage, panel) => stageOutcome(stage, phase, activePanel, panel)),
    error:runError, replay_issue:replayIssue};
}

// Never substitute source geometry for a failed recovery. Give each empty
// panel its own outcome and evidence, independent of the renderer.
export function emptyPanelNotice(stage, outcome, replay, renderError) {
  if(renderError)return {title:"GPU upload failed",message:renderError};
  if(stage?.triangles>0)return null;
  if(stage){
    const title=stage.status==="error"?"Computation error":replay?"No replay geometry":
      stage.status==="unrecovered"?"No admitted recovery":
      stage.status==="partial"?"No recovered geometry":"No emitted geometry";
    return {title,message:stage.notes?.[0]??"See run diagnostics for details."};
  }
  switch(outcome){
    case "queued":return {title:"Queued",message:"Waiting for earlier computation."};
    case "running":return {title:"Computing",message:"Geometry will appear when this stage completes."};
    case "cancelled":return {title:"Cancelled",message:"Run comparison to compute this stage."};
    case "not run":return {title:"Not executed",message:"See run diagnostics for the run outcome."};
    default:return null;
  }
}
