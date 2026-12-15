/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.ImarisNearestSpots.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** P145 nearest punctum assignment on supplied image fields after manual or external field QC. */
final class MatlabSynapsesCli {
    private MatlabSynapsesCli() {}
    static final String HELP = """
            matlab-synapses density --spots TSV --fields TSV --dimensions 2|3 --out NEW
              Spots use the Imaris image,time,group,id,x,y,z schema in micrometres (groups HOMER1 and Syp).
              Use --sets TSV instead for Imaris Position CSVs. For planar data supply z=0.
              Fields require image,time,plate,well,area_um2,keep. Enter true or false for prior field QC.
              Count distinct Syp spots assigned by at least one HOMER1 within 1 micrometre.
              Review assignments.tsv, fields.tsv and wells.tsv. No plate-level normalization is applied.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("density")) throw new IllegalArgumentException("Expected density");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("spots","sets","fields","dimensions","out"));
            return VariantScoreAnalysis.execute("matlab-synapses","density",opts,out,err,
                    (dir,manifest,warnings) -> measure(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See matlab-synapses --help.");
            return 2;
        }
    }

    private record Well(String plate, String well) {}
    private static final class Counts {
        int fields, homer, syp, assigned;
        double area;
    }
    private record Field(Well well, double area, boolean keep, List<Spot> queries, List<Spot> targets) {}

    private static void measure(Map<String,String> opts, Path dir, Map<String,Object> manifest,
            List<String> warnings) throws Exception {
        boolean planar = switch (FollowupSupport.required(opts,"dimensions")) {
            case "2" -> true;
            case "3" -> false;
            default -> throw new IOException("Set --dimensions 2 or 3 for your measurement coordinates");
        };
        var pin = input(opts,"fields");
        Map<Frame,Field> fields = new LinkedHashMap<>();
        try (var table = open(pin.path(),"image","time","plate","well","area_um2","keep")) {
            for (var r : table) {
                var frame = new Frame(field(r,"image"),field(r,"time"));
                var well = new Well(field(r,"plate"),field(r,"well"));
                boolean keep = switch (field(r,"keep")) {
                    case "true" -> true;
                    case "false" -> false;
                    default -> throw new IOException("Supply true or false for prior field QC");
                };
                double area = number(field(r,"area_um2"),"area_um2");
                if (area < 0 || keep && area == 0) throw new IOException("Use positive area for retained " + frame);
                if (fields.put(frame,new Field(well,area,keep,new ArrayList<>(),new ArrayList<>())) != null)
                    throw new IOException("Duplicate image and time " + frame);
            }
        }
        pin.check();
        manifest.put("fields_sha256",pin.sha256());
        for (Spot spot : ImarisSpotTables.read(opts,manifest)) {
            Field f = fields.get(spot.frame());
            if (f == null) throw new IOException("Missing area and QC for " + spot.frame());
            Spot p = planar ? new Spot(spot.frame(),spot.group(),spot.id(),spot.x(),spot.y(),0,spot.order()) : spot;
            switch (p.group()) {
                case "HOMER1" -> f.queries.add(p);
                case "Syp" -> f.targets.add(p);
                default -> throw new IOException("Expected HOMER1 or Syp. Found " + p.group());
            }
        }
        var wells = new LinkedHashMap<Well,Counts>();
        int empty = 0;
        try (var pairs = VariantScoreAnalysis.output(dir,"assignments.tsv","image","time","HOMER1",
                        "nearest_Syp","distance_um","assigned");
                var t = VariantScoreAnalysis.output(dir,"fields.tsv","image","time","plate","well",
                        "keep","area_um2","HOMER1","Syp","assigned_Syp","density_per_um2")) {
            for (var entry : fields.entrySet()) {
                Frame key = entry.getKey();
                Field f = entry.getValue();
                Set<String> hits = new HashSet<>();
                if (f.keep) {
                    if (f.targets.isEmpty() || f.queries.isEmpty()) ++empty;
                    var index = new ImarisNearestSpots.Index(f.targets);
                    for (Spot q : f.queries) {
                        var match = index.nearest(q);
                        boolean pass = match.point != null && match.distance <= 1;
                        if (pass) hits.add(match.point.id());
                        pairs.printRecord(key.image(),key.time(),q.id(),match.point == null ? "" : match.point.id(),
                                match.point == null ? "NA" : match.distance,pass);
                    }
                    Counts c = wells.computeIfAbsent(f.well,k -> new Counts());
                    ++c.fields;
                    c.homer += f.queries.size();
                    c.syp += f.targets.size();
                    c.assigned += hits.size();
                    c.area += f.area;
                }
                t.printRecord(key.image(),key.time(),f.well.plate,f.well.well,f.keep,f.area,
                        f.queries.size(),f.targets.size(),f.keep ? hits.size() : "NA",f.keep ? hits.size()/f.area : "NA");
            }
        }
        try (var t = VariantScoreAnalysis.output(dir,"wells.tsv","plate","well","fields","area_um2",
                "HOMER1","Syp","assigned_Syp","density_per_um2")) {
            for (var entry : wells.entrySet()) {
                Counts c = entry.getValue();
                t.printRecord(entry.getKey().plate,entry.getKey().well,c.fields,c.area,c.homer,c.syp,c.assigned,c.assigned/c.area);
            }
        }
        if (empty>0) warnings.add(empty+" retained fields lack one or both spot groups. Verify complete exports before using zeros.");
        if (wells.isEmpty()) warnings.add("No retained fields. Check prior field QC.");
        manifest.put("within_um_inclusive",1);
        manifest.put("density","Distinct assigned Syp per retained field summed over the well, divided by summed area");
    }
}
