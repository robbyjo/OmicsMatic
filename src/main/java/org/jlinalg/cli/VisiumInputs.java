/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

final class VisiumInputs {
    record Feature(String id,String name,String type) {}
    record Spot(boolean tissue,int row,int col,double y,double x) {}
    record Scale(double hires,double lowres) {}
    record Header(long entries,String version) {}
    interface Entry { void accept(int gene,int spot,long count) throws IOException; }
    private VisiumInputs() {}

    static BufferedReader reader(Path p) throws IOException {
        InputStream stream=Files.newInputStream(p);
        try {
            if (p.getFileName().toString().endsWith(".gz")) stream=new GZIPInputStream(stream,65536);
            return new BufferedReader(new InputStreamReader(stream,StandardCharsets.UTF_8.newDecoder()),65536);
        } catch (IOException failure) {stream.close();throw failure;}
    }
    static BufferedWriter zipped(Path p) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(p),65536),StandardCharsets.UTF_8),65536);
    }
    static List<Feature> features(Path p) throws IOException {
        var out=new ArrayList<Feature>();var seen=new HashSet<String>();
        try (var f=reader(p)) {
            for (String line;(line=f.readLine())!=null;) {
                String[] t=line.split("\t",-1);
                if (t.length!=3 || t[0].isBlank() || t[1].isBlank() || t[2].isBlank() || !seen.add(t[0]))
                    throw new IOException("Expected three feature columns with unique feature IDs");
                out.add(new Feature(t[0],t[1],t[2]));
            }
        }
        if (out.isEmpty()) throw new IOException("Empty feature list");
        return out;
    }
    static List<String> labels(Path p) throws IOException {
        var out=new LinkedHashSet<String>();
        try (var f=reader(p)) {
            for (String line;(line=f.readLine())!=null;)
                if (line.isBlank() || line.indexOf('\t')>=0 || !out.add(line)) throw new IOException("Expected one unique nonblank ID per line in "+p);
        }
        if (out.isEmpty()) throw new IOException("Empty label list: "+p);
        return List.copyOf(out);
    }
    static Map<String,Spot> positions(Path p) throws IOException {
        var result=new LinkedHashMap<String,Spot>();
        var required=List.of("barcode","in_tissue","array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres");
        int[] col={0,1,2,3,4,5};int n=0;
        try (var f=reader(p)) {
            for (String line;(line=f.readLine())!=null;) {
                if (++n==1 && line.startsWith("\uFEFF")) line=line.substring(1);
                var t=DelimitedData.parse(line,',',n,p);
                if (t.size()!=6) throw new IOException("Expected six classic Visium position fields at line "+n);
                if (n==1 && t.contains("in_tissue")) {
                    for (int j=0;j<col.length;j++) {
                        col[j]=t.indexOf(required.get(j));
                        if (col[j]<0) throw new IOException("Missing position header "+required.get(j));
                    }
                    continue;
                }
                String id=t.get(col[0]), flag=t.get(col[1]);
                if (!flag.equals("0") && !flag.equals("1")) throw new IOException("Invalid tissue indicator for "+id);
                int row=Integer.parseInt(t.get(col[2])),column=Integer.parseInt(t.get(col[3]));
                double y=FollowupSupport.finite(t.get(col[4]),"full-resolution pixel row"),x=FollowupSupport.finite(t.get(col[5]),"full-resolution pixel column");
                if (row<0 || column<0 || id.isBlank() || id.indexOf('\t')>=0 || result.put(id,new Spot(flag.equals("1"),row,column,y,x))!=null)
                    throw new IOException("Invalid or duplicated position for "+id);
            }
        }
        if (result.isEmpty()) throw new IOException("Empty positions file");
        return result;
    }
    static Scale scale(Path p) throws IOException {
        StringBuilder json=new StringBuilder();
        try (var f=reader(p)) {
            for (String s;(s=f.readLine())!=null;) {
                json.append(s).append('\n');
                if (json.length()>1000000) throw new IOException("Scalefactor JSON is too large");
            }
        }
        Object obj=NextflowParameters.parse(json.toString(),1000000,20000);
        if (!(obj instanceof Map<?,?> vals)) throw new IOException("Expected a scalefactor JSON object");
        return new Scale(factor(vals,"tissue_hires_scalef"),factor(vals,"tissue_lowres_scalef"));
    }
    private static double factor(Map<?,?> vals,String key) throws IOException {
        if (vals.get(key) instanceof NextflowParameters.NumberToken token) {
            double value=Double.parseDouble(token.text());
            if (Double.isFinite(value) && value>0) return value;
        }
        throw new IOException("Missing or invalid "+key);
    }

    static Set<String> probeGenes(Path p) throws IOException {
        var keep=new HashSet<String>();
        try (var f=reader(p)) {
            int id=-1,include=-1,width=0,n=0;
            for (String line;(line=f.readLine())!=null;) {
                n++;
                if (line.startsWith("#") || line.isBlank()) continue;
                var fields=DelimitedData.parse(line,',',n,p);
                if (id<0) {
                    id=fields.indexOf("gene_id");include=fields.indexOf("included");width=fields.size();
                    if (id<0 || include<0 || new HashSet<>(fields).size()!=width) throw new IOException("Probe CSV requires gene_id and included");
                    continue;
                }
                if (fields.size()!=width || fields.get(id).isBlank()) throw new IOException("Invalid probe record at "+n);
                String flag=fields.get(include);
                if (flag.equalsIgnoreCase("true")) keep.add(fields.get(id));
                else if (!flag.equalsIgnoreCase("false")) throw new IOException("Invalid probe inclusion flag at "+n);
            }
        }
        if (keep.isEmpty()) throw new IOException("Probe reference has no included genes");
        return keep;
    }

    static Header scan(Path p,int genes,int spots,Entry entry) throws IOException {
        try (var f=reader(p)) {
            if (!"%%MatrixMarket matrix coordinate integer general".equals(f.readLine())) throw new IOException("Expected an integer coordinate Matrix Market matrix");
            String line,version="";
            while ((line=f.readLine())!=null && line.startsWith("%")) {
                if (line.startsWith("%metadata_json:")) {
                    Object o=NextflowParameters.parse(line.substring(line.indexOf(':')+1).trim(),1000000,20000);
                    if (o instanceof Map<?,?> map && map.get("software_version") instanceof String s) version=s;
                }
            }
            var triple=new long[3];parse(line,triple);
            if (triple[0]!=genes || triple[1]!=spots) throw new IOException("Matrix dimensions disagree with feature and barcode files");
            long entries=triple[2],seen=0;
            for (;(line=f.readLine())!=null;) {
                parse(line,triple);
                if (++seen>entries || triple[0]<1 || triple[0]>genes || triple[1]<1 || triple[1]>spots || triple[2]<1)
                    throw new IOException("Invalid matrix coordinate or count at entry "+seen);
                entry.accept((int)triple[0]-1,(int)triple[1]-1,triple[2]);
            }
            if (seen!=entries) throw new IOException("Matrix ended after "+seen+" of "+entries+" entries");
            return new Header(entries,version);
        }
    }
    private static void parse(String line,long[] target) throws IOException {
        if (line==null) throw new EOFException("Missing matrix dimensions");
        int len=line.length(),pos=0;
        for (int j=0;j<3;j++) {
            while (pos<len && Character.isWhitespace(line.charAt(pos))) pos++;
            int start=pos;
            while (pos<len && line.charAt(pos)>='0' && line.charAt(pos)<='9') pos++;
            if (start==pos || (pos<len && !Character.isWhitespace(line.charAt(pos)))) throw new IOException("Expected three nonnegative integer fields in the matrix");
            target[j]=Long.parseLong(line,start,pos,10);
        }
        while (pos<len && Character.isWhitespace(line.charAt(pos))) pos++;
        if (pos!=len) throw new IOException("Unexpected field in the count matrix");
    }
}
