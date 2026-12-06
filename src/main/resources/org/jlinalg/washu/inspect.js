// Inspect the public application's own React model after each track's data-source promise resolves.
() => {
  const element = document.getElementById("root");
  const root = element && element._reactRootContainer;
  if (!root || !root._internalRoot) return {ready:false};
  const stack = [root._internalRoot.current];
  const interval = x => ({chromosome:x.chr, start:x.start, end:x.end});
  while (stack.length) {
    const fiber = stack.pop();
    if (fiber.sibling) stack.push(fiber.sibling);
    if (fiber.child) stack.push(fiber.child);
    const p = fiber.memoizedProps;
    if (!p || !p.trackData || !Array.isArray(p.tracks) || !p.viewRegion ||
        typeof p.viewRegion.getGenomeIntervals !== "function") continue;
    const loci = p.viewRegion.getGenomeIntervals().map(interval);
    const tracks = p.tracks.map(track => {
      const info = p.trackData[track.getId()];
      const data = info && Array.isArray(info.data) ? info.data : null;
      const aligned = info && info.alignment;
      const trackLoci=aligned ? aligned.queryRegion.getGenomeIntervals().map(interval) : loci;
      const overlaps=x=>x && trackLoci.some(l=>l.chromosome===x.chr && l.start<x.end && x.start<l.end);
      const inside = data && data.filter(x => x.locus1 ? overlaps(x.locus1) && overlaps(x.locus2) :
        (typeof x.getLocus === "function" && overlaps(x.getLocus())));
      const scores = inside ? inside.map(x=>x.score).filter(Number.isFinite) : [];
      return {name:track.name, label:track.getDisplayLabel(), type:track.type,
              loaded:!!info && !info.isLoading, error:info && info.error ? String(info.error.message || info.error) : "",
              sourceRecords:data ? data.length : null, viewRecords:inside ? inside.length : null,
              viewScoreMin:scores.length ? scores.reduce((a,b)=>Math.min(a,b),Infinity) : null,
              viewScoreMax:scores.length ? scores.reduce((a,b)=>Math.max(a,b),-Infinity) : null,
              alignment:aligned ? {primaryGenome:aligned.primaryGenome, queryGenome:aligned.queryGenome,
                 queryIntervals:aligned.queryRegion.getGenomeIntervals().map(interval), placed:aligned.drawData.length,
                 fineMode:aligned.isFineMode, strand:aligned.plotStrand || null} : null,
              resolution:info && info.meta ? info.meta.resolution : null,
              normalization:info && info.meta ? info.meta.normalization : null};
    });
    const rows = Array.from(element.querySelectorAll(".Track")).map(el => {
      const legend = el.querySelector(".TrackLegend-label");
      const rect = el.getBoundingClientRect();
      return {label:legend ? legend.textContent.trim() : null, width:rect.width, height:rect.height,
              top:rect.top, bottom:rect.bottom, svg:el.querySelectorAll("svg").length,canvas:el.querySelectorAll("canvas").length};
    });
    return {ready:tracks.length>0 && tracks.every(t=>t.loaded),genome:p.genome,
            viewInterval:p.viewRegion.getContextCoordinates().serialize(),loci,tracks,rows};
  }
  return {ready:false};
}
