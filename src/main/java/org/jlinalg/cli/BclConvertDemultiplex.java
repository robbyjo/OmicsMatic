/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

final class BclConvertDemultiplex {
    private BclConvertDemultiplex() {}
    private static final String HELP = """
            bcl-convert demultiplex --run-folder RUN --sample-sheet CSV --out NEW
              [--lanes 1,2] [--tiles 1101,1102] [--i5-orientation sequenced|reverse-complement]
            Native decoding of per-tile BCL and NextSeq 500/550 lane BCL with measured passing filters.
            Supports v1/v2 sample sheets, global OverrideCycles with one Y or I span per read and optional
            leading/trailing N cycles, and independent BarcodeMismatchesIndex1/2 from 0 to 2.
            Dual index runs need explicit i5 orientation. See results/, cycle-plan.tsv, inputs.tsv and WARNINGS.md.
            """;
    private static final Set<String> SETTINGS = Set.of("OverrideCycles","BarcodeMismatchesIndex1","BarcodeMismatchesIndex2");
    private static final Pattern SEGMENT = Pattern.compile("([YIN])([1-9][0-9]*)");
    record Plan(BclRun projected, BclSampleSheet sheet, String mask, int i7, int i5) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var o = FollowupSupport.options(args, Set.of("run-folder","sample-sheet","out","tiles","lanes","i5-orientation"));
            Path root = Path.of(FollowupSupport.required(o, "run-folder")).toAbsolutePath().normalize();
            Path destination = Path.of(FollowupSupport.required(o, "out")).toAbsolutePath().normalize();
            Path parent = destination.getParent();
            while (parent != null && !Files.exists(parent)) parent = parent.getParent();
            if (parent == null || destination.startsWith(root) || Files.isDirectory(root) &&
                    parent.toRealPath().resolve(parent.relativize(destination)).normalize().startsWith(root.toRealPath()))
                throw new IOException("Choose an output directory outside the source run");
            return VariantScoreAnalysis.execute("BCL Convert", "demultiplex", o, out, err, (work, manifest, warnings) -> {
                Path source = root.toRealPath();
                Path sheet = Path.of(FollowupSupport.required(o,"sample-sheet")).toRealPath();
                Path info = source.resolve("RunInfo.xml");
                if (!Files.isRegularFile(info)) throw new VariantScoreAnalysis.Unavailable("Restore RunInfo.xml and the matching instrument run");
                Map<Path,String> inputs = new LinkedHashMap<>();
                inputs.put(info, FollowupSupport.hash(info));
                inputs.put(sheet, FollowupSupport.hash(sheet));
                BclRun run = BclRun.open(source);
                Plan plan = readSheet(sheet, run, o.get("i5-orientation"));
                var options = new HashMap<>(o);
                if (!options.containsKey("lanes")) options.put("lanes", String.join(",",
                        plan.sheet().lanes.keySet().stream().map(Object::toString).toList()));
                Path products = Files.createDirectory(work.resolve("results"));
                BclFastqCli.writeResults(run, plan.projected(), plan.sheet(), products, options, false, inputs, warnings, false);
                RegenieRuntime.verify(inputs);
                try (var f = Files.newBufferedWriter(work.resolve("inputs.tsv"))) {
                    f.write("sha256\tfile\n");
                    for (var e : inputs.entrySet()) FollowupSupport.row(f,new String[]{e.getValue(), e.getKey().toString()});
                }
                try (var f = Files.newBufferedWriter(work.resolve("cycle-plan.tsv"))) {
                    f.write("read_number\ttype\tphysical_cycles\tfirst_retained_cycle\tlast_retained_cycle\n");
                    for (int i=0; i<run.reads().size(); i++) {
                        var physical = run.reads().get(i);
                        var effective = plan.projected().reads().get(i);
                        int offset = effective.start() - physical.start();
                        f.write((i+1) + "\t" + (physical.index()?"index":"template") + "\t" + physical.length() + "\t"
                                + (offset+1) + "\t" + (offset+effective.length()) + "\n");
                    }
                }
                manifest.put("override_cycles",plan.mask());
                manifest.put("mismatches_index_1",plan.i7());
                manifest.put("mismatches_index_2",plan.i5());
            });
        } catch (IOException | IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See bcl-convert demultiplex --help.");
            return 2;
        }
    }

    static Plan readSheet(Path file, BclRun run, String orientation) throws IOException {
        var sections = new LinkedHashMap<String,List<String>>();
        String section = "";
        for (String line : Files.readAllLines(file)) {
            String clean = line.replace("\ufeff","");
            var row = BclSampleSheet.csv(clean);
            if (row.stream().allMatch(String::isEmpty)) continue;
            String key = row.get(0);
            if (key.startsWith("[") && key.endsWith("]")) {
                section = key;
                if (sections.putIfAbsent(section,new ArrayList<>()) != null)
                    throw new IOException("Duplicate sample-sheet section " + section);
            } else {
                if (section.isEmpty()) throw new IOException("Expected a sample-sheet section before data");
                sections.get(section).add(clean);
            }
        }
        boolean v2 = sections.containsKey("[BCLConvert_Data]") || sections.containsKey("[BCLConvert_Settings]");
        String dataKey = v2 ? "[BCLConvert_Data]" : "[Data]";
        String settingsKey = v2 ? "[BCLConvert_Settings]" : "[Settings]";
        Set<String> accepted = Set.of("[Header]","[Reads]",settingsKey,dataKey);
        for (String key : sections.keySet()) if (!accepted.contains(key))
            throw new IOException("Unsupported sheet section " + key + ". Supply a documented v1/v2 conversion sheet");
        if (!sections.containsKey(dataKey) || v2 && !sections.containsKey(settingsKey))
            throw new IOException("Missing " + dataKey + (v2 ? " or " + settingsKey : ""));
        for (String line : sections.getOrDefault("[Header]",List.of())) {
            var pair = BclSampleSheet.csv(line);
            if (pair.get(0).equals("FileFormatVersion") && (pair.size()<2 || !pair.get(1).equals(v2?"2":"1")))
                throw new IOException("FileFormatVersion disagrees with the sheet's conversion sections");
        }
        var settings = new LinkedHashMap<String,String>();
        for (String line : sections.getOrDefault(settingsKey,List.of())) {
            var row = BclSampleSheet.csv(line);
            String key = row.get(0);
            if (!SETTINGS.contains(key)) throw new IOException("Unsupported BCL Convert setting " + key
                    + ". Use the original software when this setting is required");
            if (row.size()<2 || row.get(1).isBlank() || row.subList(2,row.size()).stream().anyMatch(s -> !s.isEmpty())
                    || settings.putIfAbsent(key,row.get(1))!=null) throw new IOException("Invalid or repeated setting " + key);
        }
        checkReads(sections.getOrDefault("[Reads]",List.of()),run,v2);
        String mask = settings.getOrDefault("OverrideCycles", String.join(";",run.reads().stream()
                .map(r -> (r.index()?"I":"Y") + r.length()).toList()));
        BclRun projected = project(run,mask);
        int m1 = mismatch(settings,"BarcodeMismatchesIndex1");
        int m2 = mismatch(settings,"BarcodeMismatchesIndex2");
        var data = sections.get(dataKey);
        if (data.isEmpty()) throw new IOException("Missing sample data columns in " + dataKey);
        var header = BclSampleSheet.csv(data.get(0));
        Set<String> supported = Set.of("Lane","Sample_ID","Sample_Name","Sample_Project","index","index2","Index","Index2","Description","");
        for (String col : header) if (!supported.contains(col)) throw new IOException("Unsupported sample-sheet column " + col);
        int project = header.indexOf("Sample_Project");
        var rows = new ArrayList<>(List.of("[Data]"));
        for (int i=0; i<data.size(); i++) {
            if (i>0 && project>=0) {
                var row=BclSampleSheet.csv(data.get(i));
                if (row.size()>project && !row.get(project).isEmpty()) throw new IOException(
                        "Sample_Project routing is outside this native mode. Use the original software for this sheet");
            }
            rows.add(data.get(i));
        }
        return new Plan(projected, new BclSampleSheet(rows,projected,m1,m2,orientation), mask,m1,m2);
    }

    private static int mismatch(Map<String,String> settings, String key) throws IOException {
        String value=settings.getOrDefault(key,"1");
        if (!Set.of("0","1","2").contains(value)) throw new IOException(key + " must be 0, 1 or 2");
        return Integer.parseInt(value);
    }

    private static void checkReads(List<String> lines, BclRun run, boolean v2) throws IOException {
        if (lines.isEmpty()) return;
        if (!v2) {
            var lengths=run.reads().stream().filter(r -> !r.index()).map(r -> Integer.toString(r.length())).toList();
            if (!lines.stream().map(l -> l.split(",",-1)[0].strip()).toList().equals(lengths))
                throw new IOException("Template lengths in [Reads] differ from RunInfo.xml");
            return;
        }
        Map<String,Integer> expected=new HashMap<>();
        int template=0,index=0;
        for (var r:run.reads()) expected.put((r.index() ? "Index"+(++index) : "Read"+(++template))+"Cycles",r.length());
        var seen=new HashSet<String>();
        for (String line:lines) {
            var row=BclSampleSheet.csv(line);
            if (row.size()<2 || !expected.containsKey(row.get(0)) || !seen.add(row.get(0))
                    || !row.get(1).equals(expected.get(row.get(0)).toString())
                    || row.subList(2,row.size()).stream().anyMatch(s -> !s.isEmpty()))
                throw new IOException("Unknown, repeated or inconsistent [Reads] value: " + line);
        }
    }

    static BclRun project(BclRun run,String mask) throws IOException {
        String[] parts=mask.split(";",-1);
        if (parts.length!=run.reads().size()) throw new IOException("OverrideCycles must describe each physical read");
        List<BclRun.Read> effective=new ArrayList<>();
        for (int i=0; i<parts.length; i++) {
            var physical=run.reads().get(i);
            var matcher=SEGMENT.matcher(parts[i]);
            int endsAt=0, cycles=0;
            BclRun.Read chosen=null;
            while (matcher.find()) {
                if (matcher.start()!=endsAt) throw new IOException("Unsupported OverrideCycles mask " + parts[i]);
                char type=matcher.group(1).charAt(0);
                int length=Integer.parseInt(matcher.group(2));
                if (type!='N') {
                    if (chosen!=null || (physical.index() ? type!='I' : type!='Y')) throw new IOException(
                            "Each template requires one Y span and each index one I span in this mode");
                    chosen=new BclRun.Read(Math.addExact(physical.start(),cycles),length,physical.index());
                }
                cycles=Math.addExact(cycles,length);
                endsAt=matcher.end();
            }
            if (endsAt!=parts[i].length() || cycles!=physical.length() || chosen==null)
                throw new IOException("Invalid cycle mask for read " + (i+1) + ". Cover every physical cycle with one Y or I span plus optional N cycles");
            effective.add(chosen);
        }
        return new BclRun(run.root(),run.prefix(),List.copyOf(effective),run.lanes(),run.tilesPerLane(),run.declaredTiles());
    }
}
