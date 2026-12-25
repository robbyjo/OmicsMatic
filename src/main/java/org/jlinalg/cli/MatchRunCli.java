/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.cli.MatchRunAlignment.*;
import org.jlinalg.cli.MatchRunTransfer.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class MatchRunCli {
    private MatchRunCli() {}

    static final Set<String> OPTIONS=Set.of("input","out","alignment","ppm","match-window",
            "alignment-window","min-anchors");
    static final String HELP="""
            maxlfq match --input features.tsv[.gz] --out NEW
              [--ppm 5] [--match-window 0.5] [--alignment auto|none]
              [--alignment-window 20] [--min-anchors 10]
              TSV columns: id run sample set fraction charge mass time intensity protein feature
              Use measured mass in Da and time in minutes. For unidentified rows leave both
              protein and feature empty. Give only direct identifications as labels.
              Use --alignment none only for prealigned runs. Check matches.tsv and WARNINGS.md
              before using measurements.tsv with maxlfq quantify. No licensed search or FDR control.
              See docs/literature/match-between-runs.md.
            """;
    private static final String[] HEADER="id run sample set fraction charge mass time intensity protein feature".split(" ");
    private record Design(String sample,String set,int fraction) {}
    private record Signal(String run,Label label) {}
    private static final class Peak {
        double total;
        boolean direct;
    }

    private static double valid(String text,String name,boolean zero) throws IOException {
        double v=number(text,name);
        if (v<0 || (!zero && v==0) || !text.equals(text.strip()))
            throw new IOException("Expected "+(zero ? "nonnegative " : "positive ")+name);
        return v;
    }

    private static List<Row> read(Pin input,Map<String,Design> design) throws IOException {
        List<Row> rows=new ArrayList<>();
        Set<String> ids=new HashSet<>();
        CSVFormat format=CSVFormat.TDF.builder().setQuote(null).setIgnoreEmptyLines(false)
                .setIgnoreSurroundingSpaces(false).get();
        try (var table=open(input.path(),format,HEADER)) {
            if (!table.getHeaderNames().equals(List.of(HEADER)))
                throw new IOException("Expected these TSV columns in order: "+String.join(" ",HEADER));
            for (var record:table) {
                String id=field(record,"id"),run=field(record,"run"),sample=field(record,"sample");
                String set=field(record,"set"),protein=record.get("protein"),feature=record.get("feature");
                for (String key:List.of(id,run,sample,set,protein,feature))
                    if (!key.equals(key.strip()) || key.indexOf('"')>=0 || key.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Check unquoted, unpadded identifiers for record "+record.getRecordNumber());
                if (!ids.add(id)) throw new IOException("Duplicate id "+id);
                if (protein.isEmpty()!=feature.isEmpty())
                    throw new IOException("Provide both protein and feature or leave both empty for "+id);
                int fraction=positive(field(record,"fraction"),"fraction");
                int charge=positive(field(record,"charge"),"charge");
                var info=new Design(sample,set,fraction);
                var previous=design.putIfAbsent(run,info);
                if (previous!=null && !previous.equals(info))
                    throw new IOException("Use a consistent sample, set and fraction within run "+run);
                Point p=new Point(run,set,fraction,charge,valid(field(record,"mass"),"mass",false),
                        valid(field(record,"time"),"time",true));
                Label identity=protein.isEmpty() ? null : new Label(protein,feature,charge);
                rows.add(new Row(id,sample,p,valid(field(record,"intensity"),"intensity",false),identity));
                if (rows.size()>2_000_000) throw new IOException("Use at most two million features per analysis");
            }
        }
        if (design.size()<2) throw new IOException("Supply features from at least two runs");
        return rows;
    }

    private static Result alreadyAligned(List<Point> points) {
        Map<String,Integer> sets=new TreeMap<>();
        for (Point p:points) sets.put(p.set(),0);
        int id=0;
        for (String s:sets.keySet()) sets.put(s,++id);
        return new Result(points.stream().mapToDouble(Point::time).toArray(),
                points.stream().mapToInt(p->sets.get(p.set())).toArray(),List.of(),List.of());
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> meta,List<String> warnings)
            throws IOException {
        Pin source=input(opts,"input");
        String mode=opts.getOrDefault("alignment","auto");
        if (!Set.of("auto","none").contains(mode)) throw new IOException("Use --alignment auto or none");
        boolean auto=mode.equals("auto");
        if (!auto && (opts.containsKey("alignment-window") || opts.containsKey("min-anchors")))
            throw new IOException("Use alignment settings only with --alignment auto");
        double ppm=valid(opts.getOrDefault("ppm","5"),"--ppm",false);
        double window=valid(opts.getOrDefault("match-window","0.5"),"--match-window",false);
        double wide=valid(opts.getOrDefault("alignment-window","20"),"--alignment-window",false);
        int min=positive(opts.getOrDefault("min-anchors","10"),"--min-anchors");
        if (min<2) throw new IOException("Use --min-anchors of at least 2");
        Map<String,Design> design=new TreeMap<>();
        var rows=read(source,design);
        var points=rows.stream().map(Row::point).toList();
        Result alignment=auto ? MatchRunAlignment.align(points,ppm,wide,min) : alreadyAligned(points);
        var calls=MatchRunTransfer.match(rows,alignment,ppm,window);
        meta.put("input_sha256",source.sha256());
        meta.put("ppm_inclusive",ppm);
        meta.put("match_minutes_exclusive",window);
        meta.put("alignment",mode);
        meta.put("features",rows.size());
        meta.put("runs",design.size());
        if (auto) {
            meta.put("alignment_minutes_inclusive",wide);
            meta.put("minimum_landmarks",min);
        }
        meta.put("merges",alignment.tree().size());
        try (var tree=output(dir,"merges.tsv","step","fixed_run","moving_run","similarity","landmarks",
                       "fixed_size","moving_size");
             var knots=output(dir,"knots.tsv","step","time","shift","mapped")) {
            for (var m:alignment.tree()) tree.printRecord(m.step(),m.fixedRun(),m.movingRun(),m.similarity(),
                    m.landmarks(),m.fixed().size(),m.moving().size());
            for (var k:alignment.knots()) knots.printRecord(k.step(),k.time(),k.shift(),k.mapped());
        }
        Map<Signal,Peak> signals=new LinkedHashMap<>();
        Map<String,Map<String,Integer>> counts=new TreeMap<>();
        Map<String,Integer> components=new TreeMap<>(),total=new TreeMap<>();
        try (var table=output(dir,"matches.tsv","id","run","component","aligned_time","status","donor",
                "protein","feature","charge","candidate_rows","candidate_labels","delta_ppm","delta_minutes",
                "mass","time","intensity")) {
            for (int i=0;i<rows.size();i++) {
                Row row=rows.get(i);
                Point p=row.point();
                var d=calls[i];
                boolean transfer=d.status().equals("TRANSFER");
                Label identity=transfer ? rows.get(d.donor()).label() : row.label();
                int component=alignment.component()[i];
                components.put(p.run(),component);
                counts.computeIfAbsent(p.run(),k->new TreeMap<>()).merge(d.status(),1,Integer::sum);
                total.merge(d.status(),1,Integer::sum);
                table.printRecord(row.id(),p.run(),component,alignment.aligned()[i],d.status(),
                        transfer ? rows.get(d.donor()).id() : "",identity==null ? "" : identity.protein(),
                        identity==null ? "" : identity.feature(),p.charge(),d.sources(),d.labels(),
                        transfer ? d.ppm() : "",transfer ? d.minutes() : "",p.mass(),p.time(),row.intensity());
                if (identity==null) continue;
                Peak peak=signals.computeIfAbsent(new Signal(p.run(),identity),k->new Peak());
                peak.total+=row.intensity();
                if (!Double.isFinite(peak.total)) throw new IOException("Intensity overflow in run "+p.run());
                peak.direct|=!transfer;
            }
        }
        int blank=0;
        try (var runs=output(dir,"runs.tsv","run","sample","set","fraction","component","direct","transfers",
                    "unmatched","ambiguous","present","competing");
             var data=output(dir,"measurements.tsv","protein","feature","run","sample","intensity","msms")) {
            for (var entry:design.entrySet()) {
                String run=entry.getKey();
                Design d=entry.getValue();
                var stats=counts.get(run);
                int direct=stats.getOrDefault("DIRECT",0), transfers=stats.getOrDefault("TRANSFER",0);
                if (direct+transfers==0) blank++;
                runs.printRecord(run,d.sample(),d.set(),d.fraction(),components.get(run),direct,transfers,
                        stats.getOrDefault("NO_MATCH",0),stats.getOrDefault("AMBIGUOUS",0),
                        stats.getOrDefault("PRESENT",0),stats.getOrDefault("COMPETING",0));
            }
            for (var entry:signals.entrySet()) {
                String run=entry.getKey().run();
                Label label=entry.getKey().label();
                Peak peak=entry.getValue();
                data.printRecord(label.protein(),label.feature()+"/z"+label.charge(),run,design.get(run).sample(),
                        peak.total,peak.direct ? 1 : 0);
            }
        }
        int transfers=total.getOrDefault("TRANSFER",0);
        int repeats=total.getOrDefault("DIRECT",0)+transfers-signals.size();
        int rejected=total.getOrDefault("AMBIGUOUS",0)+total.getOrDefault("COMPETING",0);
        meta.put("decisions",total);
        meta.put("repeated_direct_rows",repeats);
        meta.put("measurement_rows",signals.size());
        meta.put("runs_without_measurements",blank);
        warnings.add("WARNING. "+transfers+" transfers. No match FDR control or licensed search. Confirm direct labels, mass calibration and time windows before quantification.");
        if (!auto) warnings.add("Used input times unchanged. Verify that runs are already aligned.");
        if (new HashSet<>(components.values()).size()>1)
            warnings.add("Separate time axes. Inspect runs.tsv for set boundaries and disconnected runs. Check shared mass landmarks.");
        if (rejected>0) warnings.add("Withheld "+rejected+" ambiguous or competing features. Inspect matches.tsv.");
        if (repeats>0) warnings.add("Summed "+repeats+" repeated direct rows. Check for duplicate peaks.");
        if (blank>0) warnings.add(blank+" runs have no eligible measurements. Check missing sample coverage before quantification.");
        if (transfers==0) warnings.add("NO_RESULT. No identities transferred. Check donors, unidentified features and alignment coverage. Any measurements are direct only.");
        source.check();
    }
}
