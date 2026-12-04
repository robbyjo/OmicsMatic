/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Exact lookup on the dated two-part UK Biobank prior reference, including its global float32 rescaling. */
final class PolyfunPrior {
    static final Map<String,String> TABLES=Map.of(
        "snpvar_meta.chr1_7.parquet","cc19d9cab371851a56638ef209467bcf45f343a4ab4e03cefc4be613cc8fe7f1",
        "snpvar_meta.chr8_22.parquet","89846a37263a6181a76a86bb5300777e101bb77eae6e087cdd7721ea4148e59c");
    private static final List<String> IDS=List.of("CHR","BP","SNP","A1","A2");
    private static final String KEY="struct_pack(chrom := cast(CHR as bigint), pos := cast(BP as bigint), "+
            "lo := case when length(A1)=1 and length(A2)=1 then least(A1,A2) else A1 end, "+
            "hi := case when length(A1)=1 and length(A2)=1 then greatest(A1,A2) else A2 end)";
    private PolyfunPrior() {}

    static void extract(Path input,Path refs,Path work,Path results,Path diagnostics,int q,
                        boolean allowMissing,Map<String,Object> manifest,List<String> warnings) throws Exception {
        Class.forName("org.duckdb.DuckDBDriver");
        try (Connection db=DriverManager.getConnection("jdbc:duckdb:"+work.resolve("join.duckdb"));
             Statement sql=db.createStatement()) {
            sql.execute("SET threads=1");
            sql.execute("SET memory_limit='1GB'");
            String source;
            if (input.toString().toLowerCase(Locale.ROOT).endsWith(".parquet")) source="read_parquet("+file(input)+")";
            else {
                Path tsv=work.resolve("input.tsv");
                normalizeText(input,tsv);
                source="read_csv("+file(tsv)+",delim='\\t',header=true,all_varchar=true,quote='',escape='')";
            }
            List<String> columns=new ArrayList<>();
            try (var rows=sql.executeQuery("SELECT * FROM "+source+" LIMIT 0")) {
                var m=rows.getMetaData();
                for (int i=1;i<=m.getColumnCount();i++) columns.add(m.getColumnLabel(i));
            }
            Set<String> names=new HashSet<>();
            for (String col:columns) {
                if (!names.add(col.toLowerCase(Locale.ROOT)) || col.toLowerCase(Locale.ROOT).startsWith("__pf") ||
                    col.equalsIgnoreCase("snpvar_bin") || col.equalsIgnoreCase("SNPVAR")) throw new IOException("Ambiguous or reserved input column "+col);
            }
            if (!columns.containsAll(List.of("CHR","BP","A1","A2"))) throw new IOException("Summary statistics require CHR, BP, A1 and A2");
            sql.execute("CREATE TABLE inputs AS SELECT *, row_number() over () AS __pfrow, "+KEY+" AS __pfkey FROM "+source);
            long count=number(sql,"SELECT count(*) FROM inputs");
            if (count==0 || number(sql,"SELECT count(*) FROM inputs WHERE CHR IS NULL OR BP IS NULL OR A1 IS NULL OR A2 IS NULL OR length(A1)=0 OR length(A2)=0")!=0)
                throw new IOException("Empty input or missing variant identifiers");
            if (number(sql,"SELECT count(*) FROM (SELECT __pfkey FROM inputs GROUP BY __pfkey HAVING count(*)>1)")>0)
                throw new IOException("Duplicate summary variant key; check chromosome, position and allele order.");
            var namesSorted=new ArrayList<>(TABLES.keySet());Collections.sort(namesSorted);
            String first=file(refs.resolve(namesSorted.get(0))),second=file(refs.resolve(namesSorted.get(1)));
            sql.execute("CREATE VIEW priors AS SELECT *,0 AS __pfpart FROM read_parquet("+first+",file_row_number=true) "+
                    "UNION ALL SELECT *,1 AS __pfpart FROM read_parquet("+second+",file_row_number=true)");
            float max;
            try (var rows=sql.executeQuery("SELECT max(snpvar_bin) FROM priors")) { rows.next(); max=rows.getFloat(1); }
            float floor=(float)((double)max/q);
            Sums sums=globalSums(sql,floor);
            float scale=sums.raw/sums.clipped;
            manifest.put("reference_variants",sums.count);manifest.put("reference_max",max);
            manifest.put("prior_floor",floor);manifest.put("raw_sum",sums.raw);manifest.put("clipped_sum",sums.clipped);manifest.put("rescale_factor",scale);
            sql.execute("CREATE TABLE matched AS SELECT i.__pfrow AS original_row,p.CHR,p.BP,p.SNP,p.A1,p.A2,p.snpvar_bin,"+
                        "p.__pfpart,p.file_row_number FROM (SELECT *, "+KEY+" AS __pfkey FROM priors) p JOIN inputs i USING(__pfkey)");
            long matched=number(sql,"SELECT count(*) FROM matched"),missing=count-matched;
            manifest.put("input_variants",count);manifest.put("matched_variants",matched);manifest.put("missing_variants",missing);
            if (missing!=0) {
                String fields=String.join(",",columns.stream().map(c->"i."+identifier(c)).toList());
                try (var r=sql.executeQuery("SELECT "+fields+" FROM inputs i ANTI JOIN matched m ON i.__pfrow=m.original_row ORDER BY i.__pfrow");
                     var writer=Files.newBufferedWriter(diagnostics.resolve("missing.tsv"))) {
                    writer.write(String.join("\t",columns)+"\n");
                    while (r.next()) writeFields(r,columns.size(),writer);
                }
                String msg=missing+" variants absent from the dated reference. Inspect missing.tsv and the build and allele encodings.";
                if (!allowMissing) throw new IOException(msg+" Use --allow-missing true only to analyze the matched subset.");
                warnings.add(msg);
            }
            if (matched==0) throw new IOException("No variants matched the dated UK Biobank reference.");
            List<String> extras=columns.stream().filter(c->!IDS.contains(c)).toList();
            String fields=extras.isEmpty()?"":","+String.join(",",extras.stream().map(c->"i."+identifier(c)).toList());
            String query="SELECT m.CHR,m.BP,m.SNP,m.A1,m.A2,m.snpvar_bin,i.A1,i.A2"+fields+
                         " FROM matched m JOIN inputs i ON m.original_row=i.__pfrow ORDER BY m.__pfpart,m.file_row_number";
            long swapped=0;
            try (var r=sql.executeQuery(query);var out=Files.newBufferedWriter(results.resolve("priors.tsv"));
                 var orient=Files.newBufferedWriter(results.resolve("alleles.tsv"));
                 var fit=extras.contains("Z")?Files.newBufferedWriter(results.resolve("finemap-input.tsv")):null) {
                int z=extras.indexOf("Z");
                if (fit!=null) fit.write("CHR\tBP\tSNP\tA1\tA2\tZ\tSNPVAR\n");
                var header=new ArrayList<>(IDS);header.addAll(extras);header.add("SNPVAR");
                out.write(String.join("\t",header)+"\n");
                orient.write("SNP\tinput_A1\tinput_A2\treference_A1\treference_A2\talleles_swapped\n");
                while (r.next()) {
                    List<String> v=new ArrayList<>();for (int i=1;i<=5;i++) v.add(cell(r,i));
                    boolean flip=!v.get(3).equals(r.getString(7));
                    if (flip) swapped++;
                    orient.write(String.join("\t",v.get(2),cell(r,7),cell(r,8),v.get(3),v.get(4),Boolean.toString(flip))+"\n");
                    for (int i=0;i<extras.size();i++) v.add(cell(r,9+i));
                    v.add(Double.toString((double)(Math.max(r.getFloat(6),floor)*scale)));
                    out.write(String.join("\t",v)+"\n");
                    if (fit!=null) {
                        double stat=Double.parseDouble(v.get(5+z));
                        if (!Double.isFinite(stat)) throw new IOException("Expected a finite Z for "+v.get(2));
                        fit.write(String.join("\t",v.subList(0,5))+"\t"+(flip?-stat:stat)+"\t"+v.get(v.size()-1)+"\n");
                    }
                }
            }
            manifest.put("swapped_alleles",swapped);
            if (swapped>0) warnings.add(swapped+" input allele pairs are reversed relative to the reference. The dated script copies input statistics, including signed Z, under the reference alleles. Check alleles.tsv. When Z is supplied, use the correctly oriented finemap-input.tsv for fine-mapping.");
        }
    }

    private record Sums(float raw,float clipped,long count) {}
    private static Sums globalSums(Statement sql,float floor) throws SQLException {
        float[] raw=new float[8192],clipped=new float[8192];int used=0;long count=0;float a=0,b=0;
        try(var r=sql.executeQuery("SELECT snpvar_bin FROM priors")) {
            while (r.next()) {
                float v=r.getFloat(1);raw[used]=v;clipped[used++]=Math.max(v,floor);count++;
                if (used==raw.length) { a+=pairwise(raw,0,used);b+=pairwise(clipped,0,used);used=0; }
            }
        }
        return new Sums(a+pairwise(raw,0,used),b+pairwise(clipped,0,used),count);
    }
    // NumPy reduces contiguous float32 buffers in eight lanes and recursively splits blocks above 128.
    private static float pairwise(float[] x,int from,int n) {
        if (n<8) { float s=-0.0f;for (int i=0;i<n;i++) s+=x[from+i];return s; }
        if (n>128) { int left=(n/2)/8*8;return pairwise(x,from,left)+pairwise(x,from+left,n-left); }
        float a=x[from],b=x[from+1],c=x[from+2],d=x[from+3],e=x[from+4],f=x[from+5],g=x[from+6],h=x[from+7];
        int i=8;
        for (;i+7<n;i+=8) {
            a+=x[from+i];b+=x[from+i+1];c+=x[from+i+2];d+=x[from+i+3];
            e+=x[from+i+4];f+=x[from+i+5];g+=x[from+i+6];h+=x[from+i+7];
        }
        float s=((a+b)+(c+d))+((e+f)+(g+h));for (;i<n;i++) s+=x[from+i];return s;
    }
    private static String file(Path p) throws IOException {
        String s=p.toAbsolutePath().normalize().toString().replace('\\','/');
        if (s.matches(".*[?*\\[\\]].*")) throw new IOException("Use a literal path without DuckDB glob characters: "+p);
        return "'"+s.replace("'","''")+"'";
    }
    private static String identifier(String c) { return "\""+c.replace("\"","\"\"")+"\""; }
    private static String cell(ResultSet r,int i) throws SQLException,IOException {
        String v=r.getString(i);
        if (v==null) return "";
        if (v.indexOf('\t')>=0 || v.indexOf('\n')>=0 || v.indexOf('\r')>=0) throw new IOException("Multiline or tab-delimited field in input");
        return v;
    }
    private static void writeFields(ResultSet r,int width,Writer w) throws SQLException,IOException {
        for (int i=1;i<=width;i++) { if(i>1)w.write('\t');w.write(cell(r,i)); }w.write('\n');
    }
    private static long number(Statement sql,String query) throws SQLException {
        try(var r=sql.executeQuery(query)) { r.next();return r.getLong(1); }
    }
    private static void normalizeText(Path p,Path tsv) throws IOException {
        try(var file=Files.newInputStream(p);
            var in=new BufferedReader(new InputStreamReader(p.toString().endsWith(".gz")?new GZIPInputStream(file):file,StandardCharsets.UTF_8));
            var out=Files.newBufferedWriter(tsv)) {
            int width=0;String line;
            while ((line=in.readLine())!=null) {
                if (line.isBlank()) continue;
                String[] fields=line.strip().split("\\s+");
                if (width==0) {
                    width=fields.length;
                    if (new HashSet<>(Arrays.asList(fields)).size()!=width) throw new IOException("Duplicate input column names");
                } else if (fields.length!=width) throw new IOException("Inconsistent whitespace-delimited summary row");
                out.write(String.join("\t",fields)+"\n");
            }
            if (width==0) throw new IOException("Empty summary statistics");
        }
    }
}
