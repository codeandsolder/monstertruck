// Derive the instance-facing view from one shared wire catalogue. The
// derived properties are deliberately nonenumerable: exporting the report
// preserves the normalized, nonduplicated representation.
export function resolveCatalogue(summary){
  for(const instance of summary.instances){
    const definition=summary.mesh_catalogue[instance.mesh];
    if(!definition||definition.id!==instance.mesh)throw Error("Invalid mesh catalogue reference");
    Object.defineProperties(instance,{
      source_triangles:{value:definition.triangles},
      current:{value:definition.current},
      external:{value:definition.external},
      cluster:{value:definition.cluster}
    });
  }
  return summary;
}
