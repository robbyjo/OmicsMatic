/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.zip.ZipEntry;
import java.util.zip.ZipFile;

/** Historical IntOGen compendium lookup, keyed by the released cohort identifiers and gene symbols. */
final class IntogenNative {
    private IntogenNative() {}

    static final String HELP = """
        intogen lookup --release 2020|2023|2024 --drivers FILE --cohorts FILE [--cancer-type CODE]
            [--cohort ID[,ID...]] [--genes TABLE --gene-column gene] --out NEW
        intogen tiers --combined COHORT.stouffer.out.gz [--threshold 0.01] [--threshold-cgc 0.25]
            [--q-column QVALUE_stouffer_w] [--cgc-q-column QVALUE_CGC_stouffer_w] --out NEW
        """;

    static Set<String> options(String op) {
        return switch (op) {
            case "lookup" -> Set.of("release","drivers","cohorts","cancer-type","cohort","genes","gene-column");
            case "tiers" -> Set.of("combined","threshold","threshold-cgc","q-column","cgc-q-column");
            default -> throw new IllegalArgumentException("Unknown native IntOGen command " + op);
        };
    }

    static Map<String,Object> run(String op, Map<String,String> options, Path products) throws IOException {
        return switch (op) {
            case "lookup" -> lookup(options,products);
            case "tiers" -> IntogenNativeTiers.write(options,products);
            default -> throw new IllegalArgumentException("Unknown native IntOGen command " + op);
        };
    }

    /** Streams plain/gzip tables or reads one named member of an official ZIP without extracting it. */
    static final class Table implements AutoCloseable {
        final BufferedReader reader;
        final String header;
        final List<String> fields;
        final Path path;
        private final ZipFile zip;
        int line = 1;

        Table(Path path, Set<String> members) throws IOException {
            this.path = path;
            if (path.toString().toLowerCase(java.util.Locale.ROOT).endsWith(".zip")) {
                zip = new ZipFile(path.toFile());
                try {
                    List<? extends ZipEntry> matches = zip.stream().filter(e -> !e.isDirectory()
                            && members.contains(e.getName().substring(e.getName().lastIndexOf('/')+1))).toList();
                    if (matches.size()!=1) throw new IOException("Expected one " + members + " table in " + path
                            + ", found " + matches.size() + ". Supply the intended extracted TSV.");
                    InputStream input = zip.getInputStream(matches.get(0));
                    reader = new BufferedReader(new InputStreamReader(input,StandardCharsets.UTF_8));
                } catch (IOException | RuntimeException e) { zip.close(); throw e; }
            } else {
                zip = null;
                reader = FollowupSupport.textReader(path);
            }
            try {
                String first = reader.readLine();
                if (first==null || first.isBlank()) throw new IOException("Missing table header in " + path);
                header = first.startsWith("\ufeff") ? first.substring(1) : first;
                fields = List.of(header.split("\t",-1));
                if (new LinkedHashSet<>(fields).size()!=fields.size()) throw new IOException("Duplicate column name in " + path);
            } catch (IOException | RuntimeException e) { close(); throw e; }
        }

        int index(String name) throws IOException {
            int col = fields.indexOf(name);
            if (col<0) throw new IOException("Missing required column " + name + " in " + path);
            return col;
        }

        String next() throws IOException {
            String row;
            do { row=reader.readLine(); line++; } while (row!=null && row.isEmpty());
            return row;
        }

        String value(String[] row,int col) throws IOException {
            if (col>=row.length || row[col].isEmpty()) throw new IOException("Missing " + fields.get(col) + " at " + path + " line " + line);
            return row[col];
        }

        @Override public void close() throws IOException {
            try { reader.close(); } finally { if (zip!=null) zip.close(); }
        }
    }

    private static final class Evidence {
        int occurrences;
        final Set<String> cohorts = new LinkedHashSet<>(), cancers = new LinkedHashSet<>(),
                methods = new LinkedHashSet<>(), roles = new LinkedHashSet<>();

        void add(String cohort,String cancer,String method,String role) {
            occurrences++; cohorts.add(cohort); cancers.add(cancer);
            methods.addAll(Arrays.asList(method.split(",",-1))); roles.add(role);
        }
    }

    private record Cohorts(Map<String,String> indexed, Set<String> selected) {}

    private static Cohorts cohorts(Table table,String release,String disease,Set<String> wanted,Path target) throws IOException {
        int c=table.index("COHORT"), cancer=table.index(release.equals("2020")?"CANCER_TYPE":"CANCER");
        var indexed=new LinkedHashMap<String,String>();
        var selected=new LinkedHashSet<String>();
        try (var out=Files.newBufferedWriter(target)) {
            out.write(table.header+"\n");
            String line;
            while ((line=table.next())!=null) {
                String[] row=line.split("\t",-1);
                String id=table.value(row,c), type=table.value(row,cancer);
                if (indexed.putIfAbsent(id,type)!=null) throw new IOException("Duplicate cohort identifier in " + table.path + ": " + id);
                if ((disease==null || disease.equals(type)) && (wanted==null || wanted.contains(id))) {
                    selected.add(id);out.write(line+"\n");
                }
            }
        }
        return new Cohorts(indexed,selected);
    }

    private static List<String> genes(Map<String,String> options) throws IOException {
        if (!options.containsKey("genes")) {
            if (options.containsKey("gene-column")) throw new IOException("--gene-column requires --genes.");
            return null;
        }
        List<String> result=new ArrayList<>();
        try (var in=new Table(Path.of(options.get("genes")),Set.of())) {
            int col=in.index(options.getOrDefault("gene-column","gene"));
            String line;
            while ((line=in.next())!=null) result.add(in.value(line.split("\t",-1),col));
        }
        return result;
    }

    private static Map<String,Object> lookup(Map<String,String> opts,Path out) throws IOException {
        String release=FollowupSupport.required(opts,"release");
        String date=switch(release) {
            case "2020" -> "2020-02-01"; case "2023" -> "2023-05-31"; case "2024" -> "2024-09-20";
            default -> throw new IOException("Select --release 2020, 2023 or 2024.");
        };
        String disease=opts.get("cancer-type");
        Set<String> wanted=opts.containsKey("cohort")?new LinkedHashSet<>(List.of(opts.get("cohort").split(",",-1))):null;
        if (wanted!=null && wanted.contains("")) throw new IOException("Supply complete comma-separated cohort IDs.");
        List<String> queries=genes(opts);
        Set<String> querySet=queries==null?null:new LinkedHashSet<>(queries);
        var evidence=new LinkedHashMap<String,Evidence>();
        List<String> warnings=new ArrayList<>();
        Cohorts cohorts;
        try (var data=new Table(Path.of(FollowupSupport.required(opts,"cohorts")),Set.of("cohorts.tsv"))) {
            cohorts=cohorts(data,release,disease,wanted,out.resolve("cohorts.tsv"));
        }
        int total=0, examined=0, matched=0, ragged=0, nonstandardRoles=0;
        try (var data=new Table(Path.of(FollowupSupport.required(opts,"drivers")),Set.of("Compendium_Cancer_Genes.tsv","drivers.tsv"));
             var raw=Files.newBufferedWriter(out.resolve("drivers.tsv"));
             var calls=Files.newBufferedWriter(out.resolve("cohort-gene-evidence.tsv"))) {
            if (data.fields.contains("IS_DRIVER")!=release.equals("2024")) throw new IOException("The driver header differs from the selected release. Pair the matching compendium and cohort archives.");
            int symbol=data.index("SYMBOL"),cohort=data.index("COHORT"),cancer=data.index("CANCER_TYPE"), transcript=data.index("TRANSCRIPT"),
                    role=data.index("ROLE"),method=data.index("METHODS"),q=data.index("QVALUE_COMBINATION"), muts=data.index("MUTATIONS"),samples=data.index("SAMPLES");
            raw.write(data.header+"\n");
            calls.write("source_row\tgene\ttranscript\tcohort\tcancer_type\tmethods\tmutations\tsamples\tqvalue_combination\trole\tsource_fields\n");
            String line;
            while ((line=data.next())!=null) {
                total++;
                String[] row=line.split("\t",-1);
                String id=data.value(row,cohort),type=data.value(row,cancer),gene=data.value(row,symbol);
                if (!type.equals(cohorts.indexed().get(id))) throw new IOException("Driver cohort or cancer type missing from the paired release at "
                        + data.path + " line " + data.line + ": " + id + " / " + type);
                if (!cohorts.selected().contains(id)) continue;
                examined++;
                if (querySet!=null && !querySet.contains(gene)) continue;
                if (role>=row.length) throw new IOException("Missing ROLE field at "+data.path+" line "+data.line);
                String mode=row[role], methods=data.value(row,method);
                String probability=data.value(row,q);
                double pv;
                try { pv=Double.parseDouble(probability); } catch (NumberFormatException e) { throw new IOException("Invalid combination q-value at line "+data.line,e); }
                if (!(pv>=0 && pv<=1)) throw new IOException("Combination q-value is outside [0,1] at line "+data.line);
                matched++;if (row.length!=data.fields.size()) ragged++;
                if (!Set.of("Act","LoF","ambiguous").contains(mode)) nonstandardRoles++;
                raw.write(line+"\n");
                calls.write(String.join("\t",Integer.toString(total),gene,data.value(row,transcript),id,type,methods,data.value(row,muts),
                        data.value(row,samples),probability,mode,Integer.toString(row.length))+"\n");
                evidence.computeIfAbsent(gene,k->new Evidence()).add(id,type,methods,mode);
            }
        }
        if (wanted!=null && !cohorts.selected().containsAll(wanted)) {
            var missing=new LinkedHashSet<>(wanted);missing.removeAll(cohorts.selected());
            warnings.add("Requested cohorts absent from the selected release or cancer type: "+String.join(", ",missing));
        }
        if (cohorts.selected().isEmpty()) warnings.add("No released cohort matched the exact selector. The colorectal disease code is COREAD in 2020 and COADREAD in 2023 and 2024.");
        else if (matched==0) warnings.add("No released driver record matched the supplied cohort and gene selection.");
        if (ragged>0) warnings.add(ragged+" selected source rows differ in width from their header. drivers.tsv preserves these rows. Cluster and domain annotations in ragged suffixes cannot be assigned reliably.");
        if (nonstandardRoles>0) warnings.add(nonstandardRoles+" selected records have a nonstandard released ROLE. Its literal value is retained.");
        if (queries==null) queries=new ArrayList<>(evidence.keySet());
        try (var writer=Files.newBufferedWriter(out.resolve("gene-evidence.tsv"))) {
            writer.write("gene\tdriver_rows\tdistinct_cohorts\tcohorts\tcancer_types\tmethods\troles\n");
            for (String gene:queries) {
                Evidence e=evidence.get(gene);
                if (e==null) writer.write(gene+"\t0\t0\t\t\t\t\n");
                else writer.write(String.join("\t",gene,Integer.toString(e.occurrences),Integer.toString(e.cohorts.size()),String.join(",",e.cohorts),
                        String.join(",",e.cancers),String.join(",",e.methods),String.join(",",e.roles))+"\n");
            }
        }
        return Map.of("release",date,"source_driver_rows",total,"source_cohorts",cohorts.indexed().size(),
                "selected_cohorts",cohorts.selected().size(),"cohort_driver_rows",examined,"matched_rows",matched,"distinct_matched_genes",evidence.size(),
                "reported_gene_rows",queries.size(),"ragged_matched_rows",ragged,"warnings",warnings);
    }
}
