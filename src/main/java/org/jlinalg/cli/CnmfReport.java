/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Normalize each usage row before grouping. Only aggregate summaries leave the reader. */
final class CnmfReport {
    private CnmfReport() {}
    private record Hit(String gene, double score, int order) {}
    private static final Comparator<Hit> BEST = Comparator.comparingDouble(Hit::score).reversed()
            .thenComparingInt(Hit::order);
    private static final class Group {
        final double[] totals;
        int size;
        Group(int k) { totals = new double[k]; }
    }

    static void run(Path spectra, Path usage, boolean atlas, int top, Path dir,
                    Map<String,Object> m, List<String> w) throws IOException {
        int k = rank(spectra,atlas,top,dir,m,w);
        var cells = new HashSet<String>();
        var groups = new LinkedHashMap<String,Group>();
        int skip = atlas ? 2 : 1;
        try (var t = parse(usage,atlas)) {
            var it = t.iterator();
            if (!it.hasNext()) throw new IOException("Missing usage header");
            var header = it.next();
            if (header.size()!=k+skip || !header.get(0).equals(atlas ? "index" : "cell")
                    || (atlas && !header.get(1).equals("level_3_annot")))
                throw new IOException("Usage header must match the requested layout and spectrum width");
            checkPrograms(header,skip,atlas ? "cNMF_" : "");
            double[] row = new double[k];
            while (it.hasNext()) {
                var r = it.next();
                if (r.size()!=header.size()) throw new IOException("Incorrect width at usage record " + r.getRecordNumber());
                if (!cells.add(identifier(r.get(0)))) throw new IOException("Duplicate usage cell at record " + r.getRecordNumber());
                String label = atlas ? identifier(r.get(1)) : "all";
                double sum = 0;
                for (int j=0;j<k;j++) {
                    row[j] = number(r.get(j+skip),"program usage");
                    if (row[j]<0) throw new IOException("Negative usage at record " + r.getRecordNumber());
                    sum += row[j];
                }
                if (!(sum>0 && Double.isFinite(sum)))
                    throw new IOException("Expected a positive finite total usage at record " + r.getRecordNumber());
                var group = groups.computeIfAbsent(label, key -> new Group(k));
                group.size++;
                for (int j=0;j<k;j++) group.totals[j] += row[j]/sum;
            }
        }
        if (cells.isEmpty()) throw new IOException("Supply at least one usage row");
        try (var out = output(dir,"mean-usage.tsv","group","cells","program","mean_fraction")) {
            for (var entry : groups.entrySet()) {
                var g = entry.getValue();
                for (int j=0;j<k;j++) out.printRecord(entry.getKey(),g.size,j+1,g.totals[j]/g.size);
            }
        }
        m.put("cells",cells.size());
        m.put("groups",groups.size());
        m.put("programs",k);
        m.put("top_requested",top);
        if (atlas) w.add("WARNING. Compare program identities using their genes. Program numbers are local to each fit. Group means weight cells equally.");
    }

    private static CSVParser parse(Path file, boolean atlas) throws IOException {
        return (atlas ? CSVFormat.RFC4180 : CSVFormat.TDF).parse(FollowupSupport.textReader(file));
    }

    static String identifier(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.codePoints().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonblank identifiers without outer spaces or control characters");
        return s;
    }

    private static void checkPrograms(CSVRecord header, int start, String prefix) throws IOException {
        for (int j=start;j<header.size();j++)
            if (!header.get(j).equals(prefix+(j-start+1)))
                throw new IOException("Expected consecutive program columns from " + prefix + "1");
    }

    private static int rank(Path file, boolean atlas, int top, Path dir, Map<String,Object> m, List<String> w)
            throws IOException {
        var genes = new HashSet<String>();
        var missing = new ArrayList<String>();
        var hits = new ArrayList<PriorityQueue<Hit>>();
        try (var t = parse(file,atlas)) {
            var it = t.iterator();
            if (!it.hasNext()) throw new IOException("Missing spectra header");
            var header = it.next();
            if (header.size()<3 || !header.get(0).equals(atlas ? "" : "gene"))
                throw new IOException("Expected gene score rows with at least two programs. Check --layout");
            checkPrograms(header,1,"");
            for (int i=1;i<header.size();i++) hits.add(new PriorityQueue<>(BEST.reversed()));
            while (it.hasNext()) {
                var r = it.next();
                if (r.size()!=header.size()) throw new IOException("Incorrect spectrum width at record " + r.getRecordNumber());
                String gene = identifier(r.get(0));
                if (!genes.add(gene)) throw new IOException("Duplicate gene " + gene);
                if (atlas && r.get(1).isEmpty()) {
                    for (int j=2;j<r.size();j++)
                        if (!r.get(j).isEmpty()) throw new IOException("Partially missing program scores for " + gene);
                    missing.add(gene);
                    continue;
                }
                for (int j=0;j<hits.size();j++) {
                    var heap = hits.get(j);
                    double score = number(r.get(j+1),"gene score");
                    if (heap.size()==top && score<=heap.element().score) continue;
                    if (heap.size()==top) heap.remove();
                    heap.add(new Hit(gene,score==0 ? 0 : score,genes.size()));
                }
            }
        }
        int usable = genes.size() - missing.size();
        if (usable==0) throw new IOException("Supply at least one complete gene score row");
        if (!missing.isEmpty()) {
            try (var skipped = output(dir,"unscored.tsv","gene")) {
                for (String gene : missing) skipped.printRecord(gene);
            }
            w.add("WARNING. " + missing.size() + " genes have no published score in any program. Review unscored.tsv before interpreting rankings.");
        }
        m.put("unscored_genes",missing.size());
        if (usable<top) w.add("WARNING. Reduced --top to " + usable + " available genes.");
        try (var out = output(dir,"top-genes.tsv","program","rank","gene","score")) {
            for (int j=0;j<hits.size();j++) {
                int rank = 0;
                for (var h : hits.get(j).stream().sorted(BEST).toList())
                    out.printRecord(j+1,++rank,h.gene,h.score);
            }
        }
        m.put("genes",genes.size());
        return hits.size();
    }
}
