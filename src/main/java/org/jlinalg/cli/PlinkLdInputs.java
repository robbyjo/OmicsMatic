/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.CancellationException;

import org.jlinalg.genetics.HardcallLd;
import org.jlinalg.genetics.PlinkBedDataset;

/** A common FAM-ordered founder frame and selected BIM rows in original order. */
final class PlinkLdInputs implements AutoCloseable {
    record Marker(int chr, String id, int bp, String a1, String a2, long ordinal) {}

    private static final PlinkBedDataset.Limits LIMITS = PlinkBedDataset.Limits.defaults();
    private static final Set<String> NON_AUTOSOMES = Set.of("0","23","24","25","26","X","Y","XY","MT");
    private final PlinkBedDataset bed;
    private final List<AnalysisFileSupport.Pin> pins;
    private final List<Marker> markers;
    private final HardcallLd.Frame frame, femaleFrame;

    private PlinkLdInputs(PlinkBedDataset bed, List<AnalysisFileSupport.Pin> pins,
                          List<Marker> markers, HardcallLd.Frame frame, HardcallLd.Frame femaleFrame) {
        this.bed = bed;
        this.pins = List.copyOf(pins);
        this.markers = List.copyOf(markers);
        this.frame = frame;
        this.femaleFrame = femaleFrame;
    }

    static PlinkLdInputs open(Map<String,String> options, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        return open(options,manifest,warnings,false);
    }

    static PlinkLdInputs open(Map<String,String> options, Map<String,Object> manifest,
                              List<String> warnings, boolean includeX) throws IOException {
        return open(options, manifest, warnings, includeX, null, null);
    }

    @FunctionalInterface
    interface RowSink {
        void accept(Marker marker, HardcallLd.Calls calls) throws IOException;
    }

    /** Validate and stream selected BED rows without retaining the full BIM marker list. */
    static void stream(Map<String,String> options, Map<String,Object> manifest, List<String> warnings,
                       RowSink sink) throws IOException {
        try (var input = open(options, manifest, warnings, false, sink, null)) {
            input.check();
        }
    }

    static PlinkLdInputs regional(Map<String,String> options, Map<String,Object> manifest,
                                  List<String> warnings, PlinkLdRegions.Selection selection) throws IOException {
        return open(options, manifest, warnings, false, null, selection);
    }

    private static PlinkLdInputs open(Map<String,String> options, Map<String,Object> manifest,
                                      List<String> warnings, boolean includeX, RowSink sink,
                                      PlinkLdRegions.Selection selection) throws IOException {
        Path prefix = Path.of(FollowupSupport.required(options,"bfile")).toAbsolutePath().normalize();
        var pins = new ArrayList<AnalysisFileSupport.Pin>();
        for (String ext : List.of("fam","bim","bed")) {
            var input = AnalysisFileSupport.Pin.read(Path.of(prefix + "." + ext));
            pins.add(input);
            manifest.put(ext + "_sha256", input.sha256());
        }
        // Validate the whole fileset before selecting by ordinal. Raw calls are valid
        // even when a monomorphic marker has a PLINK 0 placeholder allele.
        var bed = PlinkBedDataset.open(prefix, Set.of());
        try {
            Set<String> keep = selection(options, "keep", 2, pins, manifest);
            int[] selected = founders(bed.samples(), keep, warnings);
            int[] females = null;
            if (includeX) {
                int before = selected.length;
                selected = Arrays.stream(selected).filter(i -> bed.samples().get(i).sex() != 0).toArray();
                int unknown = before-selected.length;
                if (unknown != 0) warnings.add("Excluded " + unknown + " founders with unknown FAM sex in all regions.");
                if (selected.length < 2) throw new IOException("Select at least two founders with FAM sex 1 or 2");
                females = Arrays.stream(selected).filter(i -> bed.samples().get(i).sex() == 2).toArray();
                manifest.put("excluded_unknown_sex_founders",unknown);
                manifest.put("female_founders",females.length);
                manifest.put("male_founders",selected.length-females.length);
            }
            Set<String> extract = selection(options, "extract", 1, pins, manifest);
            var limits = new HardcallLd.Limits(LIMITS.maximumSamples(), LIMITS.maximumSamples(),
                    LIMITS.maximumEstimatedRetainedBytes(), HardcallLd.Limits.defaults().pairWordWork());
            var frame = HardcallLd.frame("plink-ld-founders", bed.samples().size(), selected, limits,
                    PlinkLdInputs::checkInterrupt);
            manifest.put("fam_samples", bed.samples().size());
            manifest.put("founders", selected.length);
            manifest.put("bim_markers", bed.variantCount());
            var markers = new ArrayList<Marker>();
            int count = readMarkers(Path.of(prefix + ".bim"), bed.variantCount(), extract, warnings, includeX,
                    markers, sink, frame, bed, selection);
            manifest.put("selected_markers", count);
            var femaleFrame = females == null || females.length == 0 ? null :
                    HardcallLd.frame("plink-ld-female-founders",bed.samples().size(),females,limits,
                            PlinkLdInputs::checkInterrupt);
            return new PlinkLdInputs(bed, pins, markers, frame, femaleFrame);
        } catch (IOException | RuntimeException | Error ex) {
            try { bed.close(); } catch (IOException close) { ex.addSuppressed(close); }
            throw ex;
        }
    }

    private static Set<String> selection(Map<String,String> opts, String name, int width,
                                         List<AnalysisFileSupport.Pin> pins, Map<String,Object> manifest)
            throws IOException {
        if (!opts.containsKey(name)) return null;
        var input = AnalysisFileSupport.input(opts, name);
        pins.add(input);
        manifest.put(name + "_sha256", input.sha256());
        var ids = new HashSet<String>();
        long bytes = 0;
        try (var file = FollowupSupport.textReader(input.path())) {
            for (String line; (line = file.readLine()) != null;) {
                checkInterrupt();
                if (line.isBlank()) continue;
                bytes += 128L + 2L * line.length();
                if (line.length() > LIMITS.maximumLineBytes() || bytes > LIMITS.maximumEstimatedRetainedBytes())
                    throw new IOException("Reduce the size of --" + name + " or the length of its identifiers");
                String[] fields = line.strip().split("[ \\t]+");
                if (fields.length != width || line.indexOf('\uFFFD') >= 0)
                    throw new IOException("Expected " + (width == 2 ? "FID IID" : "one marker ID")
                            + " per line without a header in --" + name);
                if (!ids.add(String.join("\t", fields))) throw new IOException("Duplicate ID in --" + name);
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty --" + name + " selection");
        return ids;
    }

    private static int[] founders(List<PlinkBedDataset.Sample> samples, Set<String> keep,
                                  List<String> warnings) throws IOException {
        int[] selected = new int[samples.size()];
        int count = 0, excluded = 0;
        for (int i = 0; i < samples.size(); ++i) {
            var sample = samples.get(i);
            if (keep != null && !keep.remove(sample.familyId() + "\t" + sample.individualId())) continue;
            if (sample.founder()) selected[count++] = i;
            else excluded++;
        }
        if (keep != null && !keep.isEmpty())
            throw new IOException(keep.size() + " --keep FID IID pairs absent from FAM. Check exact spelling and remove any header");
        if (excluded > 0)
            warnings.add("WARNING. Excluded " + excluded + " nonfounders. Check FAM parent IDs and the intended founder subset.");
        if (count < 2) throw new IOException("Select at least two founders with both FAM parent IDs equal to 0");
        return Arrays.copyOf(selected, count);
    }

    private static int readMarkers(Path path, long expectedRows, Set<String> extract,
                                            List<String> warnings, boolean includeX, List<Marker> markers,
                                            RowSink sink, HardcallLd.Frame frame, PlinkBedDataset bed,
                                            PlinkLdRegions.Selection selection) throws IOException {
        int count = 0;
        var ids = new HashSet<String>();
        boolean[] seen = new boolean[includeX ? 26 : 23];
        long memory = LIMITS.maximumEstimatedRetainedBytes();
        if (includeX) memory = Math.max(memory, Runtime.getRuntime().maxMemory()/3);
        if (sink != null || selection != null) memory = Runtime.getRuntime().maxMemory()/3;
        int previousChr = 0, previousBp = 0, placeholders = 0;
        long ordinal = 0, excluded = 0, bytes = 0;
        try (var bim = Files.newBufferedReader(path)) {
            for (String line; (line = bim.readLine()) != null;) {
                checkInterrupt();
                if (line.isBlank()) continue;
                long row = ordinal++;
                String[] f = line.strip().split("[ \\t]+");
                if (f.length != 6) throw new IOException("Expected six BIM fields at marker " + ordinal);
                String id = f[1];
                boolean requested = extract == null || extract.contains(id);
                if (!requested && selection == null) continue;
                boolean x = includeX && (f[0].equals("23") || f[0].equals("X"));
                boolean xy = includeX && (f[0].equals("25") || f[0].equals("XY"));
                if (!x && !xy && NON_AUTOSOMES.contains(f[0])) {
                    if (extract != null && requested && !ids.add(id)) throw new IOException("Duplicate extracted BIM marker ID " + id);
                    excluded++;
                    continue;
                }
                int chr;
                try { chr = x ? 23 : xy ? 25 : Integer.parseInt(f[0]); }
                catch (NumberFormatException ex) { throw new IOException("Invalid BIM chromosome at " + id, ex); }
                if (!x && !xy && (chr < 1 || chr > 22 || !f[0].equals(Integer.toString(chr))))
                    throw new IOException("Require canonical autosomes 1 through 22 at BIM marker " + id);
                if (requested && (selection == null || extract != null) && (id.equals(".") || !ids.add(id)))
                    throw new IOException("Missing or duplicate BIM marker ID " + id);
                long bp = Long.parseLong(f[3]);
                if (bp < 0 || bp > Integer.MAX_VALUE || (chr == previousChr && bp < previousBp)
                        || (chr != previousChr && seen[chr]))
                    throw new IOException("Group BIM chromosomes and sort nonnegative 32-bit positions within each block at " + id);
                seen[chr] = true;
                previousChr = chr;
                previousBp = (int) bp;
                if (selection != null) {
                    // Observe all positions before extraction so a split site cannot appear biallelic.
                    if (!selection.visit(chr, (int) bp) || !requested) continue;
                    if (extract == null && (id.equals(".") || !ids.add(id)))
                        throw new IOException("Missing or duplicate regional BIM marker ID " + id);
                }
                if (f[4].contains(",") || f[5].contains(",")
                        || (f[4].equalsIgnoreCase(f[5]) && !placeholder(f[4])))
                    throw new IOException("Check biallelic BIM allele labels at " + id);
                if (placeholder(f[4]) || placeholder(f[5])) placeholders++;
                bytes += sink == null ? (selection == null ? 384L : 640L) + 2L * line.length() : 144L + 2L * id.length();
                if ((sink == null && !includeX && selection == null && markers.size() >= LIMITS.maximumSelectedVariants()) || bytes > memory)
                    throw new IOException("Selected BIM metadata exceeds capacity. Select fewer markers with --extract");
                Marker marker = new Marker(chr, id, (int) bp, f[4], f[5], row);
                count++;
                if (sink == null) markers.add(marker);
                else sink.accept(marker, HardcallLd.encode(frame, bed.readPackedRow(row), PlinkLdInputs::checkInterrupt));
            }
        }
        if (ordinal != expectedRows) throw new IOException("BIM changed while selecting LD markers");
        if (extract != null && ids.size() != extract.size())
            throw new IOException((extract.size() - ids.size()) + " --extract IDs absent from BIM rows. Check IDs and chromosomes");
        if (excluded > 0)
            warnings.add("WARNING. Skipped " + excluded + (includeX ? " BIM rows outside autosomes and X." : " nonautosomal or unplaced BIM rows. Review chromosome selection."));
        if (count == 0 && selection == null) throw new IOException(includeX
                ? "Select autosomal or X markers for pruning" : "Select at least one autosomal marker for LD");
        if (placeholders > 0)
            warnings.add("WARNING. Preserved " + placeholders + " markers with 0 or . allele labels. Check their BIM coding before interpreting signed LD.");
        return count;
    }

    private static boolean placeholder(String allele) {
        return allele.equals("0") || allele.equals(".");
    }

    private static void checkInterrupt() {
        if (Thread.currentThread().isInterrupted()) throw new CancellationException("LD analysis interrupted");
    }

    List<Marker> markers() { return markers; }
    int founders() { return frame.selectedSamples(); }
    int females() { return femaleFrame == null ? 0 : femaleFrame.selectedSamples(); }

    HardcallLd.Calls encoded(int index) throws IOException {
        return encoded(markers.get(index));
    }

    HardcallLd.Calls encoded(Marker marker) throws IOException {
        return encoded(marker,false);
    }

    HardcallLd.Calls encoded(Marker marker, boolean femaleOnly) throws IOException {
        if (femaleOnly && femaleFrame == null) throw new IOException("No selected female founders");
        return HardcallLd.encode(femaleOnly ? femaleFrame : frame, bed.readPackedRow(marker.ordinal()),
                PlinkLdInputs::checkInterrupt);
    }

    void check() throws IOException {
        for (var pin : pins) {
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
                throw new IOException("Input changed during LD analysis. Restore " + pin.path());
        }
    }

    @Override public void close() throws IOException { bed.close(); }
}
