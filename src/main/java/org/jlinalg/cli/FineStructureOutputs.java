/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.genetics.FineStructurePosterior;
import org.jlinalg.phylogeny.NewickTree;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamConstants;
import javax.xml.stream.XMLStreamException;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class FineStructureOutputs {
    private FineStructureOutputs() {}

    static Map<String,Object> validate(String operation, Path products, List<String> labels,
                                       Map<String,String> options, List<String> warnings) throws IOException {
        try (var generated = Files.list(products)) {
            for (Path file : generated.toList()) {
                if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS))
                    throw new IOException("Unexpected output path " + file.getFileName());
            }
        }
        return switch (operation) {
            case "paint-original", "combine-original" -> matrices(products,operation,options,warnings);
            case "extract-original" -> extraction(products,options,labels);
            case "mcmc-original" -> mcmc(required(products,"mcmc.xml"),labels,options);
            case "tree-original" -> tree(required(products,"tree.xml"),labels);
            default -> throw new IOException("Unknown original output format");
        };
    }

    private static Map<String,Object> extraction(Path dir, Map<String,String> options, List<String> labels) throws IOException {
        boolean coincidence = options.get("extract").equals("coincidence");
        String name = coincidence ? "meancoincidence.csv" : "X2.csv";
        var populationCounts = new HashSet<Integer>();
        long states;
        try (var reader = Files.newBufferedReader(Path.of(options.get("state")))) {
            states = FineStructurePosterior.readPartitions(reader,labels,(ordinal,pops) -> populationCounts.add(pops.length));
        }
        int n;
        try (var reader = Files.newBufferedReader(required(dir,name))) {
            String first = reader.readLine();
            String[] header = first.strip().split("\\s*,\\s*",-1);
            n = header.length - 1;
            if (!header[0].equals(coincidence ? "coincidence" : "relXmat") || n < 1)
                throw new IOException("Invalid original extraction header");
            var columns = Arrays.asList(header).subList(1,header.length);
            if (coincidence) {
                if (n != labels.size() || !new HashSet<>(columns).equals(new HashSet<>(labels)))
                    throw new IOException("Coincidence matrix does not cover all original individuals");
            } else {
                if (!populationCounts.contains(n)) throw new IOException("Copying matrix has an unknown population count");
                for (int i = 0; i < n; i++) {
                    if (!columns.get(i).equals(Integer.toString(i))) throw new IOException("Invalid original group index");
                }
            }
            for (int row = 0; row < n; row++) {
                String line = reader.readLine();
                if (line == null) throw new IOException("Truncated original extraction matrix");
                String[] fields = line.strip().split("\\s*,\\s*",-1);
                if (fields.length != header.length || !fields[0].equals(columns.get(row)))
                    throw new IOException("Extraction matrix has incomplete or reordered rows");
                for (int col = 0; col < n; col++) {
                    double value = finite(fields[col+1],"extracted matrix value");
                    if (value < 0 || coincidence && (value > 1 || row == col && value != 1))
                        throw new IOException("Original extracted value outside expected domain");
                }
            }
            for (String line; (line = reader.readLine()) != null;)
                if (!line.isBlank()) throw new IOException("Extra rows in original extraction matrix");
        }
        return Map.of("saved_input_partitions",states,"individuals",labels.size(),"matrix_dimension",n,
            "values",(long)n*n,"extractor",coincidence ? "meancoincidence" : "X2");
    }

    private static Path required(Path dir, String name) throws IOException {
        Path path = dir.resolve(name);
        if (!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS) || Files.size(path) == 0)
            throw new IOException("Original process produced no complete " + name);
        return path;
    }

    private record Matrix(List<String> recipients, List<String> donors, double sum, int emptyRows, Double factor) {}

    private static double finite(String text, String field) throws IOException {
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) {
            // The field name, rather than a potentially identifying row, is reported.
        }
        throw new IOException("Nonfinite or nonnumeric original " + field);
    }

    private static long integer(String text, String name) throws IOException {
        try { return Long.parseLong(text.trim()); }
        catch (NumberFormatException invalid) { throw new IOException("Invalid original " + name,invalid); }
    }

    private static Matrix matrix(Path path, boolean regional) throws IOException {
        int first = regional ? 2 : 1;
        List<String> donors = null;
        var recipients = new ArrayList<String>();
        var distinct = new HashSet<String>();
        Double factor = null;
        double total = 0;
        int empty = 0;
        try (var input = Files.newBufferedReader(path)) {
            for (String line; (line = input.readLine()) != null;) {
                line = line.strip();
                if (line.isEmpty()) continue;
                String[] fields = line.split("\\s+");
                if (line.startsWith("#")) {
                    if (fields[0].equalsIgnoreCase("#Cfactor")) {
                        if (fields.length != 2 || factor != null) throw new IOException("Malformed or repeated #Cfactor");
                        factor = finite(fields[1],"#Cfactor");
                    }
                    continue;
                }
                if (donors == null) {
                    if (fields.length <= first || regional && !fields[1].equals("num.regions"))
                        throw new IOException("Incomplete original matrix header in " + path.getFileName());
                    donors = List.copyOf(Arrays.asList(fields).subList(first,fields.length));
                    if (new HashSet<>(donors).size() != donors.size()) throw new IOException("Repeated donor label");
                    continue;
                }
                if (fields.length != donors.size() + first || !distinct.add(fields[0]))
                    throw new IOException("Malformed or duplicated recipient row in " + path.getFileName());
                recipients.add(fields[0]);
                if (regional && finite(fields[1],"number of regions") < 0) throw new IOException("Negative region count");
                double sum = 0;
                for (int j = first; j < fields.length; j++) {
                    double value = finite(fields[j],"copying matrix value");
                    if (value < 0) throw new IOException("Negative original matrix value in " + path.getFileName());
                    sum += value;
                }
                if (sum == 0) empty++;
                total += sum;
            }
        }
        if (donors == null || recipients.isEmpty() || !Double.isFinite(total))
            throw new IOException("Empty or unreportable matrix in " + path.getFileName());
        return new Matrix(List.copyOf(recipients),donors,total,empty,factor);
    }

    private static Map<String,Object> matrices(Path dir, String operation, Map<String,String> options,
                                                List<String> warnings) throws IOException {
        boolean paint = operation.equals("paint-original");
        String prefix = paint ? "paint" : "combined";
        Matrix base = matrix(required(dir,prefix + ".chunkcounts.out"),false);
        if (base.sum == 0) throw new IOException("No copied chunks observed across the complete table");
        if (base.emptyRows > 0) warnings.add("The original reports zero copied chunks for " + base.emptyRows + " recipients.");
        Map<String,Object> result = new LinkedHashMap<>();
        result.put("recipients",base.recipients.size());
        result.put("donors",base.donors.size());
        result.put("total_chunk_count",base.sum);
        for (String suffix : FineStructureOriginal.MATRIX_SUFFIXES.subList(1,FineStructureOriginal.MATRIX_SUFFIXES.size())) {
            Matrix other = matrix(required(dir,prefix + suffix),suffix.startsWith(".region"));
            if (!other.recipients.equals(base.recipients) || !other.donors.equals(base.donors))
                throw new IOException("Recipient or donor order differs in " + suffix);
        }
        if (paint) {
            boolean standalone = FineStructureStandaloneRuntime.PAINTER.equals(options.get("release"));
            Matrix proportions = matrix(required(dir,standalone ? "paint.priorprobs.out" : "paint.prop.out"),false);
            if (!proportions.recipients.equals(base.recipients) || !proportions.donors.equals(base.donors))
                throw new IOException("Painting proportions refer to a different roster");
            result.put("em_records",em(required(dir,"paint.EMprobs.out"),base.recipients,
                    (long) FollowupSupport.integer(options,"em-iterations",0,0,Integer.MAX_VALUE) + 1,standalone));
            if (standalone) {
                result.put("recorded_haplotypes",standaloneSamples(required(dir,"paint.samples.out"),base.recipients,
                    FollowupSupport.bool(options,"haploid",false) ? 1 : 2, FollowupSupport.integer(options,"samples",10,0,Integer.MAX_VALUE)));
                required(dir,"paint.copyprobsperlocus.out.gz");
            } else required(dir,"paint.samples.out.gz");
        } else {
            if (base.factor == null || base.factor <= 0)
                throw new IOException("The original combined counts lack a usable positive #Cfactor. Check region coverage and painting inputs");
            result.put("cfactor",base.factor);
            if (FineStructureStandaloneRuntime.COMBINER.equals(options.get("release")) && base.donors.size() > 1)
                warnings.add("ChromoCombine 0.0.4 repeats the penultimate donor value in the final column of its two written regional matrices. The original estimates #Cfactor before writing these tables. Use the input paintings for regional donor values.");
            if (!base.donors.equals(base.recipients))
                warnings.add("The combined matrix uses differing recipient and donor rosters. Clustering requires matching individuals in both axes.");
        }
        return result;
    }

    private static long standaloneSamples(Path file, List<String> recipients, int ploidy, int samples) throws IOException {
        long seen = 0;
        int paths = 0;
        try (var reader = Files.newBufferedReader(file)) {
            String header = reader.readLine();
            if (header == null || !header.startsWith("EM_iter = ")) throw new IOException("Missing original painting sample header");
            for (String line; (line = reader.readLine()) != null;) {
                if (!line.startsWith("HAP ")) {
                    int delimiter = line.indexOf(' ');
                    if (seen == 0 || delimiter < 1 || integer(line.substring(0,delimiter),"sampled path index") != ++paths)
                        throw new IOException("Missing or invalid sampled donor path in original painting output");
                    continue;
                }
                if (seen > 0 && paths != samples) throw new IOException("Incorrect number of sampled donor paths");
                paths = 0;
                int hap = (int)(seen % ploidy) + 1;
                int individual = Math.toIntExact(seen / ploidy);
                if (individual >= recipients.size() || !line.strip().equals("HAP " + hap + " " + recipients.get(individual)))
                    throw new IOException("Original painting sample and expected recipient order differ");
                seen++;
            }
        }
        if (paths != samples || seen != (long)recipients.size() * ploidy) throw new IOException("Missing source haplotypes in painting output");
        return seen;
    }

    private static long em(Path file, List<String> recipients, long recordsPerRecipient, boolean standalone) throws IOException {
        int person = -1;
        long records = 0;
        try (var in = Files.newBufferedReader(file)) {
            for (String line; (line = in.readLine()) != null;) {
                line = line.strip();
                if (line.isEmpty()) continue;
                if (standalone ? person < 0 || records == recordsPerRecipient : line.startsWith("EMPAR for ")) {
                    if (person >= 0 && records != recordsPerRecipient) throw new IOException("Incomplete original EM trajectory");
                    if (++person >= recipients.size() || !recipients.get(person).equals(standalone ? line : line.substring(10)))
                        throw new IOException("EM output has mismatched recipient order");
                    records = 0;
                } else {
                    String[] fields = line.split("\\s+");
                    if (person < 0 || fields.length < 4 || integer(fields[0],"EM iteration") != records++)
                        throw new IOException("Invalid original EM iteration");
                    for (int i = 1; i < fields.length; i++) finite(fields[i],"EM likelihood or parameter");
                }
            }
        }
        if (person + 1 != recipients.size() || records != recordsPerRecipient)
            throw new IOException("Missing terminal EM records or recipients");
        return recordsPerRecipient * recipients.size();
    }

    static long partitions(Path xml, List<String> labels) throws IOException {
        try (var input = Files.newBufferedReader(xml)) {
            return FineStructurePosterior.readPartitions(input,labels,(ordinal,groups) -> {});
        }
    }

    private static final Set<String> HEADER = Set.of("burnin","mcmclength","skip","runtype");
    private static final Set<String> RECORD = Set.of("Number","Posterior","K","Pop");
    private record Trace(Map<String,String> header, long count, long first, long last, String tree) {}

    private static Trace inspectXml(Path file, List<String> labels, boolean trace) throws IOException {
        var factory = XMLInputFactory.newFactory();
        factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);
        factory.setProperty(XMLInputFactory.IS_SUPPORTING_EXTERNAL_ENTITIES,false);
        factory.setXMLResolver((a,b,c,d) -> { throw new XMLStreamException("External documents are disallowed"); });
        var header = new HashMap<String,String>();
        var record = new HashMap<String,String>();
        boolean inHeader = false, inRecord = false;
        long count = 0, first = -1, last = -1;
        String tree = null;
        try (var input = Files.newBufferedReader(file)) {
            var xml = factory.createXMLStreamReader(input);
            try {
                while (xml.hasNext()) {
                    int event = xml.next();
                    if (event == XMLStreamConstants.DTD) throw new IOException("External or embedded XML declarations are disallowed");
                    if (event == XMLStreamConstants.START_ELEMENT) {
                        String name = xml.getLocalName();
                        if (name.equals("header")) inHeader = true;
                        else if (name.equals("Iteration")) { inRecord = true; record.clear(); }
                        else if (inHeader && HEADER.contains(name)) {
                            if (header.put(name,xml.getElementText().strip()) != null) throw new IOException("Repeated original header " + name);
                        } else if (inRecord && RECORD.contains(name)) {
                            if (record.put(name,xml.getElementText().strip()) != null) throw new IOException("Repeated original iteration field " + name);
                        } else if (name.equals("Tree")) {
                            if (tree != null) throw new IOException("More than one fitted tree in original result");
                            tree = xml.getElementText().strip();
                        }
                    } else if (event == XMLStreamConstants.END_ELEMENT) {
                        String name = xml.getLocalName();
                        if (name.equals("header")) inHeader = false;
                        if (!name.equals("Iteration")) continue;
                        inRecord = false;
                        if (trace) {
                            if (!record.keySet().containsAll(RECORD) || !header.containsKey("skip"))
                                throw new IOException("Missing original posterior, K, iteration number or thinning interval");
                            finite(record.get("Posterior"),"log posterior");
                            long k = integer(record.get("K"),"number of populations");
                            long number = integer(record.get("Number"),"MCMC iteration number");
                            long step = integer(header.get("skip"),"thinning interval");
                            long groups = record.get("Pop").chars().filter(ch -> ch == '(').count();
                            if (k != groups || k < 1 || k > labels.size() || step < 1 || number < 0 ||
                                count == 0 && number != 0 || count > 0 && number - last != step)
                                throw new IOException("Invalid population count or saved iteration schedule");
                            if (count == 0) first = number;
                            last = number;
                        }
                        count++;
                    }
                }
            } finally { xml.close(); }
        } catch (XMLStreamException malformed) {
            throw new IOException("Invalid original XML",malformed);
        }
        return new Trace(header,count,first,last,tree);
    }

    static Map<String,Object> mcmc(Path file, List<String> labels, Map<String,String> options) throws IOException {
        long partitions = partitions(file,labels);
        Trace result = inspectXml(file,labels,true);
        Map<String,String> header = result.header();
        if (!"MCMC".equalsIgnoreCase(header.get("runtype")) || !header.keySet().containsAll(HEADER) ||
            partitions < 1 || result.count() != partitions)
            throw new IOException("Missing original MCMC header or saved partitions");
        for (var mapping : Map.of("iterations","mcmclength","burnin","burnin","thin","skip").entrySet()) {
            if (options.containsKey(mapping.getKey()) &&
                integer(options.get(mapping.getKey()),mapping.getKey()) != integer(header.get(mapping.getValue()),mapping.getValue()))
                throw new IOException("Original MCMC header differs from requested " + mapping.getKey());
        }
        long length = integer(header.get("mcmclength"),"MCMC length");
        long step = integer(header.get("skip"),"thinning interval");
        if (length < 1 || result.last() > length || result.last() < length - step)
            throw new IOException("Original MCMC stopped before the requested final sampling interval");
        return Map.of("individuals",labels.size(),"saved_iterations",partitions,"first_saved_iteration",result.first(),
            "last_saved_iteration",result.last(),"sampling_iterations",length,"thin",step,
            "burnin",integer(header.get("burnin"),"burn-in"));
    }

    static Map<String,Object> tree(Path file, List<String> labels) throws IOException {
        Trace parsed = inspectXml(file,labels,false);
        if (parsed.tree() == null || parsed.tree().isEmpty() || partitions(file,labels) < 1)
            throw new IOException("Missing fitted original tree or its population partition");
        String text = parsed.tree();
        NewickTree fit = NewickTree.parse(text.endsWith(";") ? text : text + ";");
        Set<String> tips = new HashSet<>();
        for (var node : fit.nodes()) {
            if (node.isLeaf() && !tips.add(node.label())) throw new IOException("Repeated individual in fitted tree");
        }
        if (tips.size() != labels.size() || !tips.containsAll(labels)) throw new IOException("Fitted tree and input counts have different individuals");
        return Map.of("individuals",labels.size(),"newick_tips",tips.size(),"newick_nodes",fit.nodes().size());
    }
}
