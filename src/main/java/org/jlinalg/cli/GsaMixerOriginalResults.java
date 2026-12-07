/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import com.google.gson.Strictness;
import com.google.gson.stream.JsonReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class GsaMixerOriginalResults {
    private GsaMixerOriginalResults() {}

    static JsonObject model(Path file, String operation, List<Integer> chromosomes) throws IOException {
        GsaMixerOriginal.requireProduct(file);
        var obj = new JsonObject();
        try (var reader = new JsonReader(Files.newBufferedReader(file))) {
            reader.setStrictness(Strictness.LENIENT);
            reader.beginObject();
            while (reader.hasNext()) {
                String key=reader.nextName();
                if (Set.of("analysis","options","params").contains(key)) {
                    if (obj.has(key)) throw new IOException("Duplicate original model field "+key);
                    obj.add(key,JsonParser.parseReader(reader));
                } else reader.skipValue();
            }
            reader.endObject();
            if (reader.peek()!=com.google.gson.stream.JsonToken.END_DOCUMENT) throw new IOException("Trailing original model data");
        }
        if (!obj.has("analysis") || !"plsa".equals(obj.get("analysis").getAsString()) ||
                !obj.has("params") || !obj.has("options")) throw new IOException("Expected original partitioned PLSA model in "+file);
        JsonObject p=obj.getAsJsonObject("params"), o=obj.getAsJsonObject("options");
        String flag=operation.equals("baseline") ? "gsa_base" : "gsa_full";
        if (!o.has(flag) || !o.get(flag).getAsBoolean() || !p.has("type") || !"AnnotUnivariateParams".equals(p.get("type").getAsString()))
            throw new IOException("Expected a GSA-MiXeR "+operation+" fit with annotated univariate parameters");
        var actual=new ArrayList<Integer>();
        if (o.has("chr2use")) for (var chr:o.getAsJsonArray("chr2use")) actual.add(chr.getAsInt());
        if (!actual.equals(chromosomes)) throw new IOException("Model chromosome order "+actual+" differs from requested "+chromosomes);
        for (String key:List.of("num_snp","num_tag","sum_weights","totalhet","trait1_nval")) {
            if (!o.has(key) || !Double.isFinite(o.get(key).getAsDouble()) || o.get(key).getAsDouble()<=0)
                throw new IOException("The original model lacks positive finite "+key+". Check trait/reference overlap");
        }
        if (o.get("num_tag").getAsDouble()>o.get("num_snp").getAsDouble()) throw new IOException("More tags than reference SNPs");
        for (String key:List.of("s","l","sig2_zeroA","sig2_zeroL","p_gene","p_annot")) {
            if (!p.has(key) || !Double.isFinite(p.get(key).getAsDouble())) throw new IOException("Invalid fitted parameter "+key);
        }
        vectors(p,"sig2_gene","genenames");
        vectors(p,"sig2_annot","annonames");
        return obj;
    }

    private static void vectors(JsonObject params,String key,String labels) throws IOException {
        if (!params.has(key) || !params.has(labels)) throw new IOException("Missing fitted parameter "+key);
        var values=params.getAsJsonArray(key);
        var names=params.getAsJsonArray(labels);
        if (values.size()==0 || values.size()!=names.size()) throw new IOException("Fitted parameter count differs for "+key);
        var seen=new HashSet<String>();
        for (int i=0;i<values.size();i++) {
            String label=names.get(i).getAsString();
            JsonElement value=values.get(i);
            if (label.isBlank() || !seen.add(label) || !Double.isFinite(value.getAsDouble()) || value.getAsDouble()<0)
                throw new IOException("Missing, repeated or invalid fitted "+labels+" entry "+label);
        }
    }

    static void publish(String op,Path stage,List<Integer> ids,Map<String,String> opts,Map<String,Object> details,List<String> warnings) throws IOException {
        Path products=stage.resolve("original"), result=stage.resolve("results.tsv");
        if (op.equals("split")) {
            split(products,result,ids,details,warnings);
        } else if (op.equals("prepare-ld")) {
            var rows=new ArrayList<String[]>();
            for (int id:ids) {
                Path bin=products.resolve("reference.chr"+id+".bin");
                GsaMixerOriginal.requireProduct(bin);
                int snps=packedSnps(bin);
                rows.add(new String[]{Integer.toString(id),Integer.toString(snps),Long.toString(Files.size(bin)),FollowupSupport.hash(bin)});
            }
            FollowupSupport.table(result,List.of("chromosome","reference_snps","packed_ld_bytes","sha256"),rows);
        } else {
            if (!Files.isRegularFile(products.resolve("model.done"))) throw new IOException("Missing original model.done completion marker");
            JsonObject fit=model(products.resolve("model.json"),op,ids);
            JsonObject o=fit.getAsJsonObject("options");
            details.put("reference_snps",o.get("num_snp").getAsLong());
            details.put("tag_snps",o.get("num_tag").getAsLong());
            details.put("sum_weights",o.get("sum_weights").getAsDouble());
            if (op.equals("baseline") || FollowupSupport.bool(opts,"make-snps-file",false)) {
                var summary=snpTable(products.resolve("model.snps.csv"),ids);
                long rows=summary.values().stream().mapToLong(Long::longValue).sum();
                if (rows!=o.get("num_snp").getAsLong()) throw new IOException("Per-SNP table and model reference counts differ");
                details.put("per_chromosome_snp_rows",summary);
            }
            if (op.equals("full")) {
                Path table=products.resolve("model.go_test_enrich.csv");
                if (opts.containsKey("annot-file-test")) annotations(products.resolve("model.annot_test_enrich.csv"),details,warnings);
                enrich(table,opts.getOrDefault("go-all-genes-label","coding_genes"),details,warnings);
                try { Files.createLink(result,table); }
                catch (IOException | UnsupportedOperationException unavailable) { Files.copy(table,result); }
            } else {
                var rows=new ArrayList<String[]>();
                for (String key:List.of("num_snp","num_tag","sum_weights","totalhet","trait1_nval"))
                    rows.add(new String[]{key,o.get(key).getAsString()});
                FollowupSupport.table(result,List.of("metric","value"),rows);
            }
        }
    }

    static int packedSnps(Path bin) throws IOException {
        GsaMixerOriginal.requireProduct(bin);
        try (var input=Files.newInputStream(bin)) {
            byte[] header=input.readNBytes(16);
            if (header.length!=16) throw new IOException("Truncated packed LD header in "+bin.getFileName());
            var buffer=java.nio.ByteBuffer.wrap(header).order(java.nio.ByteOrder.nativeOrder());
            int snps=buffer.getInt(), tags=buffer.getInt();
            long stored=buffer.getLong();
            if (snps<=0 || snps!=tags || stored!=tags || Files.size(bin)<16L+8L*snps)
                throw new IOException("Packed LD reference lacks complete tag indices or sufficient data in "+bin.getFileName());
            return snps;
        }
    }

    private static void annotations(Path table,Map<String,Object> details,List<String> warnings) throws IOException {
        GsaMixerOriginal.requireProduct(table);
        var seen=new HashSet<String>();
        int unavailable=0,finite=0;
        try (var reader=Files.newBufferedReader(table)) {
            List<String> h=columns(reader.readLine(),false,List.of("h2","h2_base","enrich","snps","annonames"));
            for (String line;(line=reader.readLine())!=null;) {
                String[] r=fields(line,h.size());
                String name=r[h.indexOf("annonames")];
                if (name.isBlank() || !seen.add(name)) throw new IOException("Empty or duplicate original annotation "+name);
                boolean allFinite=true;
                for (String key:List.of("h2","h2_base","enrich","snps")) {
                    double value=numeric(r[h.indexOf(key)]);
                    if (!Double.isFinite(value)) {unavailable++; allFinite=false;}
                    else if (value<0) throw new IOException("Negative "+key+" for annotation "+name);
                }
                if (allFinite) finite++;
            }
        }
        if (finite==0) throw new IOException("No finite original functional-annotation enrichment rows");
        if (unavailable>0) warnings.add("Optional annotation table has "+unavailable+" undefined values. Inspect category coverage before interpretation.");
        details.put("functional_annotation_tests",seen.size());
    }

    static Map<String,Long> snpTable(Path table,List<Integer> ids) throws IOException {
        GsaMixerOriginal.requireProduct(table);
        var counts=new LinkedHashMap<String,Long>();
        for (int id:ids) counts.put(Integer.toString(id),0L);
        try (var reader=Files.newBufferedReader(table)) {
            List<String> h=columns(reader.readLine(),false,List.of("chrnumvec","h2vec","sig2beta","mafvec"));
            int previous=-1;
            var positions=ids.stream().map(Object::toString).toList();
            for (String line;(line=reader.readLine())!=null;) {
                String[] r=fields(line,h.size());
                String chr=r[h.indexOf("chrnumvec")];
                int index=positions.indexOf(chr);
                if (index<0 || index<previous) throw new IOException("Per-SNP table has unexpected chromosome order at "+chr);
                previous=index;
                double maf=Double.parseDouble(r[h.indexOf("mafvec")]);
                if (!Double.isFinite(maf) || maf<0 || maf>1) throw new IOException("Invalid original allele frequency");
                for (String name:List.of("h2vec","sig2beta")) {
                    double v=Double.parseDouble(r[h.indexOf(name)]);
                    if (!Double.isFinite(v) || v<0) throw new IOException("Invalid per-SNP "+name+" value");
                }
                counts.merge(chr,1L,Long::sum);
            }
        }
        if (counts.containsValue(0L)) throw new IOException("Empty chromosome in original per-SNP table");
        return counts;
    }

    static void enrich(Path table,String calibration,Map<String,Object> details,List<String> warnings) throws IOException {
        GsaMixerOriginal.requireProduct(table);
        var seen=new HashSet<String>();
        long finite=0,missing=0;
        boolean calibrated=false;
        try (var reader=Files.newBufferedReader(table)) {
            var h=columns(reader.readLine(),false,List.of("h2","se_h2","h2_base","enrich","se_enrich","snps","GO","NGENES","loglike_diff","loglike_df","loglike_aic"));
            for (String line;(line=reader.readLine())!=null;) {
                String[] r=fields(line,h.size());
                String name=r[h.indexOf("GO")];
                if (name.isBlank() || !seen.add(name)) throw new IOException("Empty or duplicate original gene set "+name);
                double enrich=numeric(r[h.indexOf("enrich")]);
                if (name.equals(calibration)) calibrated=Double.isFinite(enrich) && Math.abs(enrich-1)<=1e-5;
                for (String col:h) {
                    if (col.equals("GO")) continue;
                    double v=numeric(r[h.indexOf(col)]);
                    if (!Double.isFinite(v)) { missing++; continue; }
                    if (Set.of("h2","h2_base","enrich","se_h2","se_enrich","snps","NGENES","loglike_df").contains(col) && v<0)
                        throw new IOException("Negative original "+col+" for "+name);
                }
                double df=numeric(r[h.indexOf("loglike_df")]), diff=numeric(r[h.indexOf("loglike_diff")]), aic=numeric(r[h.indexOf("loglike_aic")]);
                if (Double.isFinite(df) && Double.isFinite(diff) && Double.isFinite(aic)) {
                    double expected=2*(diff-df);
                    if (Math.abs(aic-expected)>1e-7*Math.max(1,Math.max(Math.abs(expected),Math.abs(diff)+Math.abs(df))))
                        throw new IOException("Inconsistent original AIC for "+name);
                    if (!name.equals(calibration) && !name.equals("base") && Double.isFinite(enrich)) finite++;
                }
            }
        }
        if (!calibrated || finite==0) throw new IOException("No usable original enrichment results or invalid reference category "+calibration);
        details.put("original_gene_set_rows",seen.size());
        details.put("finite_nonreference_enrichment_and_aic",finite);
        details.put("unavailable_numeric_fields",missing);
        if (missing>0) warnings.add("The gene-set table contains "+missing+" blank or nonfinite numeric fields, including any undefined reference-category statistics. Inspect SNP coverage, standard errors and AIC before using a gene-set row.");
    }

    private static double numeric(String s) {
        return switch (s.toLowerCase(java.util.Locale.ROOT)) {
            case "", "nan", "na" -> Double.NaN;
            case "inf","+inf","infinity","+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf","-infinity" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(s);
        };
    }

    private static void split(Path products,Path result,List<Integer> ids,Map<String,Object> details,List<String> warnings) throws IOException {
        long total=0;
        var rows=new ArrayList<String[]>();
        for (int id:ids) {
            Path shard=products.resolve("trait.chr"+id+".sumstats.gz");
            GsaMixerOriginal.requireProduct(shard);
            long count=0;
            try (var reader=FollowupSupport.textReader(shard)) {
                List<String> h=columns(reader.readLine(),false,List.of("CHR"));
                int chr=h.indexOf("CHR");
                for (String line;(line=reader.readLine())!=null;) {
                    if (!fields(line,h.size())[chr].equals(Integer.toString(id))) throw new IOException("Misplaced row in "+shard.getFileName());
                    count++;
                }
            }
            if (count==0) warnings.add("Chromosome "+id+" had no input rows. Check the GWAS CHR labels before fitting this chromosome.");
            rows.add(new String[]{Integer.toString(id),Long.toString(count),shard.getFileName().toString()});
            total+=count;
        }
        if (total==0) throw new IOException("No GWAS rows matched the selected chromosomes");
        details.put("split_rows",total);
        FollowupSupport.table(result,List.of("chromosome","rows","original_file"),rows);
    }

    static void magma(Path stage,Map<String,Object> details) throws IOException {
        Path products=stage.resolve("original"), table=products.resolve("magma.gsa.out");
        GsaMixerOriginal.requireProduct(table);
        int geneCount=magmaTable(products.resolve("magma.step2.genes.out"),null,false);
        int setCount=magmaTable(table,stage.resolve("results.tsv"),true);
        details.put("magma_gene_tests",geneCount);
        details.put("magma_set_tests",setCount);
    }

    private static int magmaTable(Path file,Path target,boolean sets) throws IOException {
        var seen=new HashSet<String>();
        try (var reader=Files.newBufferedReader(file);
             var writer=target==null ? null : Files.newBufferedWriter(target)) {
            String line;
            do { line=reader.readLine(); } while (line!=null && (line.startsWith("#") || line.isBlank()));
            List<String> h=columns(line,true,sets ? List.of("VARIABLE","TYPE","NGENES","BETA","SE","P") : List.of("GENE","NSNPS","P"));
            if (writer!=null) FollowupSupport.row(writer,h.toArray(String[]::new));
            int name=sets ? (h.contains("FULL_NAME") ? h.indexOf("FULL_NAME") : h.indexOf("VARIABLE")) : h.indexOf("GENE");
            while ((line=reader.readLine())!=null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] r=line.strip().split("\\s+",h.size());
                if (r.length!=h.size() || !seen.add(r[name])) throw new IOException("Malformed or duplicate original MAGMA result in "+file.getFileName());
                double p=Double.parseDouble(r[h.indexOf("P")]);
                if (!Double.isFinite(p) || p<0 || p>1 || Integer.parseInt(r[h.indexOf(sets ? "NGENES" : "NSNPS")])<=0)
                    throw new IOException("Invalid original MAGMA test for "+r[name]);
                if (sets && (!"SET".equals(r[h.indexOf("TYPE")]) || !Double.isFinite(Double.parseDouble(r[h.indexOf("BETA")])) ||
                        !Double.isFinite(Double.parseDouble(r[h.indexOf("SE")])))) throw new IOException("Invalid original competitive set test for "+r[name]);
                if (writer!=null) FollowupSupport.row(writer,r);
            }
        }
        if (seen.isEmpty()) throw new IOException("No tested entries in "+file.getFileName());
        return seen.size();
    }

    private static List<String> columns(String header,boolean whitespace,List<String> required) throws IOException {
        if (header==null) throw new IOException("Expected a nonempty table header");
        List<String> names=List.of(whitespace ? header.strip().split("\\s+") : header.split("\t",-1));
        if (new HashSet<>(names).size()!=names.size() || !names.containsAll(required)) throw new IOException("Unexpected table header; required columns "+required);
        return names;
    }
    private static String[] fields(String line,int width) throws IOException {
        String[] fields=line.split("\t",-1);
        if (fields.length!=width) throw new IOException("Inconsistent width in original results table");
        return fields;
    }
}
