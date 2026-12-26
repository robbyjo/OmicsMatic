/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.MetalNative.decimal;
import static org.jlinalg.cli.MetalPooling.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Gene-level deletion and duplication tests in P114. No participant data required. */
final class MetalCnv {
    private MetalCnv() {}
    static final Set<String> OPTIONS = Set.of("cnv","out","eas","eur","meta","permutations");
    static final String HELP = """
            metal-native --cnv p114 --eas TSV --eur TSV --out NEW
              Each independent cohort needs GENE CNV_type BETA SE P N (tab-separated).
              Use Ensembl gene IDs and del or dup. Retain the union and weight signed Z by sqrt(N).
            metal-native --cnv audit --eas EASTABLE --meta METATABLE --out NEW
              Compare the published P114 files by gene and event. Does not estimate missing EUR results.
            metal-native --cnv permutations --permutations TSV --out NEW
              PERM GENE CNV_type P (tabs), one complete panel per numbered permutation.
              Inspect both thresholds and WARNINGS.md. The article and archived script differ.
              SKIP3 restore missing files. FAIL2 check columns, keys, signs and sample counts.
              See docs/literature/metal-cnv.md. Retry in a new directory.
            """;

    private static final double CUTOFF = 3.17e-5;
    private static final Pattern GENE = Pattern.compile("ENSG[0-9]{11}");
    private static final Pattern INTEGER = Pattern.compile("[1-9][0-9]*");
    private record Key(String gene, String event) {}
    private record Test(int n, double p, double z) {}
    private record Site(int start, int end, String chromosome, String symbol) {}
    private record Published(Site site, double p, double z) {}

    static void run(Map<String,String> flags, Path dir, Map<String,Object> meta,
                    List<String> warnings) throws IOException {
        String mode = flags.get("cnv");
        var inputs = switch (mode) {
            case "p114" -> List.of("eas","eur");
            case "audit" -> List.of("eas","meta");
            case "permutations" -> List.of("permutations");
            default -> throw new IOException("Choose --cnv p114, audit or permutations");
        };
        for (String key : flags.keySet())
            if (!inputs.contains(key) && !key.equals("cnv") && !key.equals("out"))
                throw new IOException("Remove --" + key + " from --cnv " + mode);
        var files = new ArrayList<Pin>();
        for (String name : inputs) {
            Pin p = input(flags,name);
            if (!files.isEmpty() && (Files.isSameFile(p.path(), files.get(0).path())
                    || p.sha256().equals(files.get(0).sha256())))
                throw new IOException("Supply distinct files for " + String.join(" and ",inputs));
            meta.put(name+"_sha256",p.sha256());
            files.add(p);
        }
        meta.put("mode",mode);
        Path first = files.get(0).path();
        switch (mode) {
            case "p114" -> pool(first,files.get(1).path(),dir,meta,warnings);
            case "audit" -> audit(first,files.get(1).path(),dir,meta,warnings);
            case "permutations" -> permutations(first,dir,meta,warnings);
        }
        for (Pin p : files) p.check();
    }

    @FunctionalInterface
    private interface ReadRow {
        void accept(String[] fields) throws IOException;
    }

    private static void read(Path file, String header, ReadRow sink) throws IOException {
        int columns = header.split(" ").length;
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            if (!header.replace(' ','\t').equals(in.readLine()))
                throw new IOException("Use tab-separated header " + header + " in " + file.getFileName());
            int line = 1;
            for (String row; (row = in.readLine()) != null;) {
                line++;
                String[] fields = row.split("\t",-1);
                try {
                    if (fields.length != columns) throw new IOException("Expected " + columns + " fields");
                    for (String f : fields)
                        if (f.isBlank() || !f.equals(f.strip()) || f.indexOf('\uFFFD') >= 0
                                || f.chars().anyMatch(Character::isISOControl))
                            throw new IOException("Missing, padded or invalid field");
                    sink.accept(fields);
                } catch (IOException ex) {
                    throw new IOException(file.getFileName() + " line " + line + ". " + ex.getMessage(),ex);
                }
            }
            if (line == 1) throw new IOException("No records in " + file.getFileName());
        }
    }

    private static Key key(String gene, String event) throws IOException {
        if (!GENE.matcher(gene).matches() || !(event.equals("del") || event.equals("dup")))
            throw new IOException("Use an unversioned human Ensembl gene ID and del or dup");
        return new Key(gene,event);
    }
    private static int count(String text, String name) throws IOException {
        if (!INTEGER.matcher(text).matches()) throw new IOException("Expected a positive integer for " + name);
        return AnalysisFileSupport.positive(text,name);
    }
    private static double pValue(String value) throws IOException {
        double p = positive(decimal(value,"P"),"P");
        if (p > 1) throw new IOException("P must be at most one");
        return p;
    }
    private static <T> void insert(Map<Key,T> table, Key key, T value) throws IOException {
        if (table.putIfAbsent(key,value) != null)
            throw new IOException("Duplicate gene and event " + key.gene + " " + key.event);
    }
    private static Map<Key,Test> cohort(Path file) throws IOException {
        var table = new LinkedHashMap<Key,Test>();
        read(file,"GENE CNV_type BETA SE P N", f -> {
            Key k = key(f[0],f[1]);
            double beta = decimal(f[2],"BETA");
            positive(decimal(f[3],"SE"),"SE");
            double p = pValue(f[4]);
            insert(table,k,new Test(count(f[5],"N"),p,signedZ(beta,Math.log(p))));
        });
        return table;
    }

    private static void add(Marker marker, int index, Test t) throws IOException {
        if (t != null) marker.add(index,new Row(marker.id,"",false,t.z/Math.sqrt(t.n),t.n,t.z,Double.NaN,t.n));
    }

    private static void pool(Path eas, Path eur, Path dir, Map<String,Object> meta,
                             List<String> warnings) throws IOException {
        var east = cohort(eas);
        var europe = cohort(eur);
        var keys = new LinkedHashSet<>(east.keySet());
        keys.addAll(europe.keySet());
        int singletons = 0, underflow = 0, passing = 0;
        try (var out = output(dir,"genes.tsv","GENE","CNV_type","N","Z","P","log10P","Direction",
                         "Q","df","I2","log10HetP","below_cutoff")) {
            for (Key k : keys) {
                var m = new Marker(k.gene,"",false,2);
                Test a = east.get(k), b = europe.get(k);
                add(m,0,a);
                add(m,1,b);
                int df = m.cohorts()-1;
                double z, p, lp;
                if (df == 0) {
                    singletons++;
                    Test t = a == null ? b : a;
                    z = t.z;
                    p = t.p;
                    lp = Math.log10(p);
                } else {
                    z = m.pooledZ();
                    lp = log10P(z);
                    p = Math.pow(10,lp);
                }
                if (p == 0) underflow++;
                if (p < CUTOFF) passing++;
                double q = m.correctedQ();
                double i2 = df > 0 && q > df ? 100*((q-df)/q) : 0;
                out.printRecord(k.gene,k.event,(long)m.adjustedN(),z,p == 0 ? NA : p,lp,
                        new String(m.direction),q,df,i2,m.heterogeneityLogP(),p < CUTOFF);
            }
        }
        meta.put("eas_tests",east.size());
        meta.put("eur_tests",europe.size());
        meta.put("union_tests",keys.size());
        meta.put("both",keys.size()-singletons);
        meta.put("below_cutoff",passing);
        meta.put("published_cutoff",CUTOFF);
        warnings.add("Confirm independent samples, matching gene definitions and the same effect direction. "
                + "Weights use the supplied N and two-sided P with the BETA sign. SE does not set the weight.");
        if (singletons > 0) warnings.add("Included " + singletons + " single-cohort tests. "
                + "A question mark indicates an absent cohort. Their heterogeneity is uninformative.");
        if (underflow > 0) warnings.add("P underflow in " + underflow + " tests. Use log10P for these rows.");
        warnings.add("The strict P < 3.17e-5 flag compares to the reported P114 threshold. "
                + "It does not calibrate a new study. Count deletion and duplication tests separately.");
    }

    private static Map<Key,Published> published(Path file, boolean combined) throws IOException {
        var table = new LinkedHashMap<Key,Published>();
        String header = combined ? "META_GENE META_P META_Zscore META_CNV_type"
                : "EAS_GENE EAS_P EAS_BETA EAS_SE EAS_CNV_type";
        read(file,header+" start end seqname gene_name", f -> {
            int t = combined ? 3 : 4;
            Key k = key(f[0],f[t]);
            double p = pValue(f[1]);
            if (!combined) positive(decimal(f[3],"EAS_SE"),"EAS_SE");
            double z = combined ? decimal(f[2],"META_Zscore")
                    : signedZ(decimal(f[2],"EAS_BETA"),Math.log(p));
            var site = new Site(count(f[t+1],"start"),count(f[t+2],"end"),f[t+3],f[t+4]);
            if (site.end < site.start) throw new IOException("Reversed coordinates");
            insert(table,k,new Published(site,p,z));
        });
        return table;
    }

    private static void audit(Path eas, Path combined, Path dir, Map<String,Object> meta,
                              List<String> warnings) throws IOException {
        var east = published(eas,false);
        var all = published(combined,true);
        int passing = 0;
        Set<String> genes = new HashSet<>();
        for (var entry : east.entrySet()) {
            var k = entry.getKey();
            Published other = all.get(k);
            if (other == null || !other.site.equals(entry.getValue().site))
                throw new IOException("Missing or conflicting meta-analysis annotation for " + k.gene + " " + k.event);
        }
        try (var out = output(dir,"audit.tsv","GENE","CNV_type","gene_name","EAS_P","EAS_Z",
                        "META_P","META_Zscore","below_cutoff","coverage")) {
            for (var entry : all.entrySet()) {
                Key k = entry.getKey();
                Published m = entry.getValue(), a = east.get(k);
                genes.add(k.gene);
                if (m.p < CUTOFF) passing++;
                out.printRecord(k.gene,k.event,m.site.symbol,a==null ? NA : a.p,a==null ? NA : a.z,
                        m.p,m.z,m.p<CUTOFF,a==null ? "META_ONLY" : "EAS_AND_META");
            }
        }
        meta.put("distinct_genes",genes.size());
        meta.put("meta_tests",all.size());
        meta.put("eas_tests",east.size());
        meta.put("meta_only",all.size()-east.size());
        meta.put("published_cutoff",CUTOFF);
        meta.put("below_cutoff",passing);
        warnings.add("This audit copies the reported META_P and rounded META_Zscore. EAS_Z uses the sign "
                + "of EAS_BETA and the two-sided EAS_P. No European results were inferred or pooled.");
        warnings.add("META_ONLY means absent from the supplied EAS table. The cutoff counts tests, "
                + "not distinct genes or independent loci. Review audit.tsv before interpretation.");
    }

    private static double percentile(double[] sorted, int n) {
        // Linear interpolation of adjacent order statistics (R type 7, NumPy linear).
        double h = (n-1)*0.05;
        int i = (int)h;
        return sorted[i] + (h-i)*(sorted[Math.min(i+1,n-1)]-sorted[i]);
    }

    private static void permutations(Path file, Path dir, Map<String,Object> meta,
                                     List<String> warnings) throws IOException {
        var ids = new HashMap<Key,Integer>();
        var panels = new TreeMap<Integer,BitSet>();
        var minima = new TreeMap<Integer,Double>();
        // Keep the lowest 5% of all values by sorting once after panel validation.
        class Collector implements ReadRow {
            int size;
            double[] p = new double[1024];
            public void accept(String[] f) throws IOException {
                int perm = count(f[0],"PERM");
                Key k = key(f[1],f[2]);
                double value = pValue(f[3]);
                if (size == 10_000_000) throw new IOException("Reduce the table to ten million tests");
                if (size == p.length) p = Arrays.copyOf(p,2*size);
                p[size++] = value;
                int index = ids.computeIfAbsent(k, ignored -> ids.size());
                BitSet panel = panels.computeIfAbsent(perm, ignored -> new BitSet());
                if (panels.size() > 100_000 || ids.size() > 200_000 || (long)ids.size()*panels.size() > 10_000_000)
                    throw new IOException("Check panel size. Maximum 100000 permutations, 200000 tests per panel and ten million values");
                if (panel.get(index)) throw new IOException("Repeated gene and event within permutation " + perm);
                panel.set(index);
                minima.merge(perm,value,Math::min);
            }
        }
        var data = new Collector();
        read(file,"PERM GENE CNV_type P",data);
        if (data.size < 20 || panels.size() < 2 || panels.lastKey() != panels.size())
            throw new IOException("Supply at least 20 rows and two or more complete permutations numbered from 1");
        for (var pair : panels.entrySet())
            if (pair.getValue().cardinality() != ids.size())
                throw new IOException("Incomplete gene and event panel for permutation " + pair.getKey());
        double[] mins = new double[panels.size()];
        int i = 0;
        try (var out = output(dir,"minima.tsv","PERM","minimum_P")) {
            for (var pair : minima.entrySet()) {
                mins[i++] = pair.getValue();
                out.printRecord(pair.getKey(),pair.getValue());
            }
        }
        Arrays.sort(mins);
        Arrays.sort(data.p,0,data.size);
        try (var out = output(dir,"thresholds.tsv","method","permutations","tests","threshold")) {
            out.printRecord("MIN_PER_PERMUTATION",panels.size(),ids.size(),percentile(mins,mins.length));
            out.printRecord("POOLED_LOWEST_FIVE_PERCENT",panels.size(),ids.size(),percentile(data.p,data.size/20));
        }
        meta.put("tests_per_permutation",ids.size());
        meta.put("permutations",panels.size());
        meta.put("pooled_lowest_count",data.size/20);
        warnings.add("P114 describes the fifth percentile of per-permutation minima. The archived "
                + "04_permute_threshold.py instead takes the fifth percentile of the lowest 5% of pooled values. "
                + "Only the minima rule targets family-wise error here. Do not substitute the pooled tail.");
        warnings.add("Check panel membership and permutation design. Supply the same complete joint panel "
                + "for every permutation. This command does not generate permutations or verify exchangeability.");
    }
}
