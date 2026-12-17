/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Label-based joins of admitted LDSC estimates and raw expression similarities. */
final class LdscExpressionTables {
    record Pair(String first, String second) {
        static Pair of(String a, String b) throws IOException {
            label(a);
            label(b);
            if (a.equals(b)) throw new IOException("Self pair for "+a);
            return a.compareTo(b)<0 ? new Pair(a,b) : new Pair(b,a);
        }
        static Pair from(CSVRecord r) throws IOException {
            return of(field(r,"trait1"),field(r,"trait2"));
        }
        @Override public String toString() { return first+" / "+second; }
    }
    private static final Pattern DECIMAL=Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");
    private final List<Pin> files=new ArrayList<>();
    final Map<Pair,Double> genetic=new LinkedHashMap<>();
    final Map<String,Map<Pair,Double>> assays=new LinkedHashMap<>();
    final List<String> traits;
    private int extra;

    LdscExpressionTables(Map<String,String> opts, Map<String,Object> manifest, List<String> warnings) throws IOException {
        traits=List.of(FollowupSupport.required(opts,"traits").split(",",-1));
        if (new HashSet<>(traits).size()!=traits.size() || traits.size()<3)
            throw new IOException("Provide at least three distinct trait IDs in --traits");
        for (String t : traits) label(t);
        if (opts.containsKey("expression")==opts.containsKey("matrices"))
            throw new IOException("Choose exactly one of --expression or --matrices");
        readGenetic(add(input(opts,"correlations")),warnings);
        if (opts.containsKey("expression")) readLong(add(input(opts,"expression")));
        else readMatrices(add(input(opts,"matrices")));
        if (assays.isEmpty()) throw new IOException("No expression assays supplied");
        if (extra>0) warnings.add("Ignored "+extra+" expression pairs outside the requested panel.");
        var hashes=new LinkedHashMap<String,String>();
        for (Pin pin : files) {
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path())))
                throw new IOException("Input changed during comparison "+pin.path());
            hashes.put(pin.path().toString(),pin.sha256());
        }
        manifest.put("comparison_input_sha256",hashes);
        manifest.put("traits",traits);
        manifest.put("unselected_expression_pairs",extra);
    }

    private Path add(Pin input) {
        files.add(input);
        return input.path();
    }
    // Keep the exact labels. The default tab-delimited format trims unquoted fields.
    private static CSVParser open(Path file, String... required) throws IOException {
        var parser=CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setHeader()
                .setSkipHeaderRecord(true).get().parse(FollowupSupport.textReader(file));
        var h=parser.getHeaderNames();
        if (!h.containsAll(List.of(required)) || h.size()!=new HashSet<>(h).size()) {
            parser.close();
            throw new IOException("Expected unique fields including "+String.join(", ",required)+" in "+file);
        }
        return parser;
    }
    private static String label(String s) throws IOException {
        if (s.isBlank() || s.equals("NA") || !s.equals(s.strip()) || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Provide a nonmissing, unpadded label for every assay and trait");
        return s;
    }
    private static double number(String s, boolean expression) throws IOException {
        if (expression && s.equals("NA")) return Double.NaN;
        double value=DECIMAL.matcher(s).matches() ? Double.parseDouble(s) : Double.NaN;
        if (!Double.isFinite(value) || (expression && Math.abs(value)>1))
            throw new IOException((expression ? "Expected rho in [-1,1] or NA, found " : "Expected a finite rg, found ")+s);
        return value==0 ? 0 : value;
    }
    private void readGenetic(Path file, List<String> warnings) throws IOException {
        var supplied=new HashMap<Pair,Double>();
        int outside=0;
        try (var table=open(file,"trait1","trait2","rg")) {
            for (var r : table) {
                Pair p=Pair.from(r);
                if (r.isMapped("status") && !"OK".equals(field(r,"status")))
                    throw new IOException("Use only admitted rg-batch correlations for "+p);
                double v=number(field(r,"rg"),false);
                if (supplied.putIfAbsent(p,v)!=null) throw new IOException("Duplicate genetic pair "+p);
                if (Math.abs(v)>1) outside++;
            }
        }
        for (int i=0;i<traits.size();i++) for (int j=i+1;j<traits.size();j++) {
            Pair p=Pair.of(traits.get(i),traits.get(j));
            Double v=supplied.remove(p);
            if (v==null) throw new IOException("Missing genetic pair "+p+". Inspect rg-batch pairs.tsv and restore a complete panel");
            genetic.put(p,v);
        }
        if (!supplied.isEmpty()) throw new IOException("Unexpected genetic pair "+supplied.keySet().iterator().next()+". Filter the genetic panel explicitly");
        if (outside>0) warnings.add("Review "+outside+" rg estimates outside [-1,1]. Retained without clipping.");
    }
    private void readLong(Path path) throws IOException {
        try (var table=open(path,"assay","trait1","trait2","rho")) {
            for (var row : table) {
                String name=label(field(row,"assay"));
                Pair p=Pair.from(row);
                var map=assays.computeIfAbsent(name,k->new HashMap<>());
                if (map.putIfAbsent(p,number(field(row,"rho"),true))!=null)
                    throw new IOException("Duplicate expression pair "+p+" in "+name);
            }
        }
        for (var map : assays.values()) {
            int n=map.size();
            map.keySet().retainAll(genetic.keySet());
            extra+=n-map.size();
        }
    }

    private void readMatrices(Path manifest) throws IOException {
        var seen=new HashSet<Path>();
        try (var rows=open(manifest,"assay","file")) {
            for (var row : rows) {
                String name=label(field(row,"assay"));
                if (assays.containsKey(name)) throw new IOException("Duplicate assay "+name);
                Path path=manifest.resolveSibling(field(row,"file")).normalize();
                if (path.getFileName()==null || path.getFileName().toString().matches("matrix\\.tsv(\\.gz)?"))
                    throw new IOException("Use raw.tsv for "+name+". The display matrix can replace undefined values with zero");
                add(Pin.read(path));
                if (!seen.add(path.toRealPath())) throw new IOException("Repeated matrix file for "+name);
                assays.put(name,matrix(path));
            }
        }
    }

    private Map<Pair,Double> matrix(Path path) throws IOException {
        var values=new HashMap<Pair,Double>();
        try (var table=open(path,"id")) {
            var header=table.getHeaderNames();
            if (!header.get(0).equals("id") || !header.subList(1,header.size()).containsAll(traits))
                throw new IOException("Expected id followed by all requested traits in "+path);
            var columns=header.subList(1,header.size());
            var remaining=new HashSet<>(columns);
            for (var row : table) {
                String a=label(field(row,"id"));
                if (!remaining.remove(a)) throw new IOException("Repeated or unexpected matrix row "+a);
                for (String b : columns) {
                    double v=number(field(row,b),true);
                    if (a.equals(b)) {
                        if (Double.isFinite(v) && Math.abs(1-v)>1e-12)
                            throw new IOException("Expected unit or NA diagonal for "+a);
                        continue;
                    }
                    Pair p=Pair.of(a,b);
                    Double prior=values.putIfAbsent(p,v);
                    if (prior!=null && Double.compare(prior,v)!=0)
                        throw new IOException("Asymmetric expression matrix for "+p);
                }
            }
            if (!remaining.isEmpty()) throw new IOException("Missing matrix row "+remaining.iterator().next());
        }
        extra+=values.size()-genetic.size();
        values.keySet().retainAll(genetic.keySet());
        return values;
    }
}
