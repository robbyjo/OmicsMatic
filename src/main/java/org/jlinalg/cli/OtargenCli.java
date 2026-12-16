/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.net.URI;
import java.net.http.*;
import java.nio.file.*;
import java.time.Duration;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R043. Recover the released otargen result and map IBD, CD and UC associations. */
final class OtargenCli {
    private OtargenCli() {}
    private static final String HELP = """
            otargen fetch --out NEW
              Download and check the R043 otargen and region tables, then compare.
            otargen compare --input all_otg_ibd_colocs.txt --regions DIR --out NEW
              Supply preselected IBD/CD/UC rows in otargen 1.1.5 format and matching
              IBD_regions.txt, CD_regions.txt and UC_regions.txt. Uses H4 > 0.75.
              Inspect unmapped rows, multiple matches and ties before using genes.tsv.
              SKIP3. Restore files or check public archive access. FAIL2. Check format and hashes.
              Use fresh output. See docs/literature/otargen.md.
            """;
    private static final String URL = "https://raw.githubusercontent.com/andersonlab/IBDVerse-sc-eQTL-code/"
            + "da2d09ca13e3c468807719877d899327518b0522/data/";
    private static final String DATA = "all_otg_ibd_colocs.txt";
    private static final Map<String,String> FILES = Map.of(
            DATA, "23d503efbee735d14c606118e678cc852cd4a03acc28a93eb76bb126a49fd0bc",
            "IBD_regions.txt", "e473d52ba63f8d93490919a73ae1890c646887281b6228e47514793bfd924e7e",
            "UC_regions.txt", "90461efabde9a31cd6e66001085031d6506503c414272379f5f2e3fb1728c69c",
            "CD_regions.txt", "5ddfc68096e08636611bd1eb29b7d3c471c9c52a46b5b1ac28e3414f26fdfc83");
    private static final String[] HEADER = {"input_row","study","trait","lead_variant","ensembl_id","symbol",
            "tissue","source","h4","region_file","loci_ID","Signal","Phenotype","start","end","distance","nearest","passes"};
    private record Key(String group, int chrom) {}
    private record Region(int position, String locus, String signal, String phenotype, int start, int end) {}
    private record Assignment(int order, double h4, String gene, Object[] fields) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            boolean fetch = op.equals("fetch");
            if (!fetch && !op.equals("compare")) throw new IllegalArgumentException("Choose fetch or compare");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    fetch ? Set.of("out") : Set.of("out","regions","input"));
            return VariantScoreAnalysis.execute("otargen",op,options,out,err,(dir,m,w) -> {
                Path regions = fetch ? Files.createDirectory(dir.resolve("data"))
                        : Path.of(FollowupSupport.required(options,"regions")).toAbsolutePath().normalize();
                if (fetch) {
                    download(regions);
                    m.put("source",URL);
                }
                var pins = new LinkedHashMap<String,Pin>();
                for (String name : new TreeSet<>(FILES.keySet())) {
                    Pin p = !fetch && name.equals(DATA) ? input(options,"input") : Pin.read(regions.resolve(name));
                    if (fetch && !p.sha256().equals(FILES.get(name)))
                        throw new IOException("Published SHA-256 mismatch for " + name);
                    m.put(name + "_sha256",p.sha256());
                    pins.put(name,p);
                }
                compare(pins,dir,m,w);
                for (var pin : pins.values()) pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See otargen --help.");
            return 2;
        }
    }

    private static void download(Path data) throws Exception {
        var http = HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(25)).build();
        for (String name : new TreeSet<>(FILES.keySet())) {
            var request = HttpRequest.newBuilder(URI.create(URL+name)).timeout(Duration.ofSeconds(90)).GET().build();
            HttpResponse<byte[]> result;
            try {
                result = http.send(request, HttpResponse.BodyHandlers.ofByteArray());
            } catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot retrieve " + name + ". Use compare with the archived tables");
            }
            if (result.statusCode() != 200) throw new VariantScoreAnalysis.Unavailable(
                    name + " returned HTTP " + result.statusCode() + ". Use compare with matching local tables");
            Files.write(data.resolve(name),result.body(),StandardOpenOption.CREATE_NEW);
        }
    }

    private static Map<Key,List<Region>> regions(Map<String,Pin> files) throws IOException {
        var result = new LinkedHashMap<Key,List<Region>>();
        for (String group : List.of("IBD","UC","CD")) {
            Path p = files.get(group + "_regions.txt").path();
            try (var t = open(p,"chr","pos","loci_ID","Signal","Phenotype","start","end")) {
                int count = 0;
                for (var r : t) {
                    int chr = positive(field(r,"chr"),"chr"), pos = positive(field(r,"pos"),"pos");
                    int start = field(r,"start").equals("0") ? 0 : positive(field(r,"start"),"start"), end = positive(field(r,"end"),"end");
                    if (pos < start || pos > end) throw new IOException("Check the region bounds in " + p);
                    result.computeIfAbsent(new Key(group,chr),k -> new ArrayList<>()).add(
                            new Region(pos,field(r,"loci_ID"),field(r,"Signal"),field(r,"Phenotype"),start,end));
                    count++;
                }
                if (count == 0) throw new IOException("No regions in " + p);
            }
        }
        return result;
    }

    private static void compare(Map<String,Pin> files, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        var regions = regions(files);
        var best = new LinkedHashMap<String,Assignment>();
        var genes = new LinkedHashMap<String,String>();
        int unmapped = 0, multiple = 0, ties = 0, records = 0, assignments = 0, passing = 0, nearest = 0;
        try (var data = open(files.get(DATA).path(),"Study","Trait_reported","Lead_variant","Gene_symbol",
                     "Molecular_trait","Tissue","Source","H4");
             var mapped = output(dir,"mapped.tsv",HEADER);
             var hits = output(dir,"hits.tsv",HEADER);
             var closest = output(dir,"nearest.tsv",HEADER);
             var top = output(dir,"top.tsv",HEADER);
             var rejected = output(dir,"unmapped.tsv","input_row","study","lead_variant","region_file");
             var list = output(dir,"genes.tsv","ensembl_id","symbol")) {
            for (CSVRecord r : data) {
                records++;
                String trait = field(r,"Trait_reported"), study = field(r,"Study"), lead = field(r,"Lead_variant");
                String group = trait.contains("Ulcerative") ? "UC" : trait.contains("Crohn") ? "CD" : "IBD";
                String gene = field(r,"Gene_symbol"), symbol = field(r,"Molecular_trait");
                String tissue = field(r,"Tissue"), source = field(r,"Source");
                String[] split = lead.split("_",-1);
                if (split.length != 4 || split[2].isBlank() || split[3].isBlank())
                    throw new IOException("Expected CHR_POS_REF_ALT at row " + records);
                int chr = positive(split[0],"chromosome"), pos = positive(split[1],"coordinate");
                double h4 = number(field(r,"H4"),"H4");
                if (h4 < 0 || h4 > 1) throw new IOException("Check H4 at row " + records);
                boolean passes = h4 > 0.75;
                List<Region> matches = regions.getOrDefault(new Key(group,chr),List.of()).stream()
                        .filter(b -> pos >= b.start && pos <= b.end).toList();
                if (matches.isEmpty()) {
                    rejected.printRecord(records,study,lead,group);
                    unmapped++;
                    continue;
                }
                if (matches.size() > 1) multiple++;
                int min = matches.stream().mapToInt(b -> Math.abs(pos-b.position)).min().orElseThrow();
                int equal = 0;
                for (var b : matches) {
                    int distance = Math.abs(pos-b.position);
                    Object[] fields = {records,study,trait,lead,gene,symbol,tissue,source,h4,group,
                            b.locus,b.signal,b.phenotype,b.start,b.end,distance,distance==min,passes};
                    mapped.printRecord(fields);
                    assignments++;
                    if (passes) {
                        hits.printRecord(fields);
                        passing++;
                        genes.putIfAbsent(gene,symbol);
                        if (distance == min) {
                            closest.printRecord(fields);
                            equal++;
                            nearest++;
                        }
                    }
                    var previous = best.get(b.locus);
                    if (previous == null || previous.h4 < h4)
                        best.put(b.locus,new Assignment(assignments,h4,gene,fields));
                }
                if (equal > 1) ties++;
            }
            if (records == 0) throw new IOException("Provide at least one colocalization");
            for (var g : genes.entrySet()) list.printRecord(g.getKey(),g.getValue());
            var ranked = new ArrayList<>(best.values());
            ranked.sort(Comparator.comparingDouble(Assignment::h4).reversed().thenComparingInt(Assignment::order));
            var seen = new HashSet<String>();
            for (var a : ranked) if (seen.add(a.gene)) top.printRecord(a.fields);
            manifest.put("plot_genes",seen.size());
        }
        manifest.put("input_rows",records);
        manifest.put("region_matches",assignments);
        manifest.put("unmapped",unmapped);
        manifest.put("multiple_matches",multiple);
        manifest.put("passing_matches",passing);
        manifest.put("genes",genes.size());
        manifest.put("nearest_passing_matches",nearest);
        manifest.put("nearest_ties",ties);
        warnings.add("WARNING. The legacy API is retired. Use the released two-decimal H4 values. Check that " +
                "inputs contain only IBD, CD and UC. The historical Gene_symbol column contains Ensembl IDs.");
        warnings.add("WARNING. " + unmapped + " rows outside regions and " + multiple +
                " with several matches. hits.tsv follows the script. nearest.tsv retains all closest passing ties (" +
                ties + " tied rows). top.tsv is the plotting selection without an H4 threshold.");
    }
}
