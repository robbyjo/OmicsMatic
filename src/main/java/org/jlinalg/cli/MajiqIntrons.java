/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Extract sample PSI for retained introns following the Geuvadis LaDDR study's released transformation. */
final class MajiqIntrons {
    private MajiqIntrons() {}
    private static final List<String> METADATA=List.of("majiq_ir_id","ec_idx","seqid","start","end","strand",
            "gene_id","gene_id_base","gene_name","event_type","is_denovo","event_denovo","ref_exon_start",
            "ref_exon_end","other_exon_start","other_exon_end");

    static BufferedReader reader(Path file) throws IOException {
        InputStream raw=Files.newInputStream(file);
        try {
            InputStream stream=file.toString().endsWith(".gz") ? new GZIPInputStream(raw) : raw;
            return new BufferedReader(new InputStreamReader(stream,StandardCharsets.UTF_8));
        } catch (IOException e) { raw.close(); throw e; }
    }

    private static boolean intron(String text) throws IOException {
        return switch(text.strip().toLowerCase(Locale.ROOT)) {
            case "true","t","1","yes" -> true;
            case "false","f","0","no","","na","nan","n/a","null" -> false;
            default -> throw new IOException("Unrecognized is_intron value: "+text);
        };
    }

    private static String value(String[][] fields,int index,int alt) {
        String[] parts=fields[index];
        return parts[parts.length==1 ? 0 : alt];
    }

    static long extract(Path input,Path output) throws IOException {
        try (var source=reader(input); var writer=Files.newBufferedWriter(output)) {
            String line;
            do { line=source.readLine(); } while (line!=null && (line.startsWith("#") || line.isBlank()));
            if (line==null) throw new IOException("The PSI file contains no TSV header");
            List<String> names=Arrays.asList(line.split("\t",-1));
            var index=new LinkedHashMap<String,Integer>();
            for (int i=0;i<names.size();i++) if (index.putIfAbsent(names.get(i),i)!=null)
                throw new IOException("Duplicate PSI header "+names.get(i));
            for (String column:List.of("seqid","start","end","strand","gene_id","is_intron"))
                if (!index.containsKey(column)) throw new IOException("Missing PSI column "+column);
            String suffix=null;
            for (String choice:List.of(" raw_psi_mean"," psi"," PSI")) if (names.stream().anyMatch(n->n.endsWith(choice))) { suffix=choice; break; }
            if (suffix==null) throw new IOException("No sample PSI columns ending in ' raw_psi_mean', ' psi' or ' PSI'");
            var metadata=METADATA.stream().filter(n->index.containsKey(n) || Set.of("majiq_ir_id","ec_idx","gene_id_base").contains(n)).toList();
            var selected=new ArrayList<Integer>();
            var header=new ArrayList<>(metadata);
            for (int i=0;i<names.size();i++) if (names.get(i).endsWith(suffix)) {
                String sample=names.get(i).substring(0,names.get(i).length()-suffix.length());
                if (sample.isBlank() || header.contains(sample)) throw new IOException("Ambiguous PSI sample name "+sample);
                header.add(sample); selected.add(i);
            }
            writer.write(String.join("\t",header)); writer.newLine();
            long sourceRow=0,retained=0;
            while ((line=source.readLine())!=null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] row=line.split("\t",-1);
                if (row.length!=names.size()) throw new IOException("PSI row "+(sourceRow+1)+" has an unexpected column count");
                String[][] fields=new String[row.length][];
                int alternatives=1;
                for (int i=0;i<row.length;i++) {
                    fields[i]=row[i].split(";",-1);
                    alternatives=Math.max(alternatives,fields[i].length);
                }
                for (String[] field:fields) if (field.length!=1 && field.length!=alternatives)
                    throw new IOException("Inconsistent semicolon-delimited fields on PSI row "+(sourceRow+1));
                for (int alt=0;alt<alternatives;alt++) {
                    if (!intron(value(fields,index.get("is_intron"),alt))) continue;
                    String gene=value(fields,index.get("gene_id"),alt);
                    String base=gene.split("\\.",2)[0];
                    String ec=index.containsKey("ec_idx") ? value(fields,index.get("ec_idx"),alt) : Long.toString(sourceRow);
                    String chrom=value(fields,index.get("seqid"),alt), strand=value(fields,index.get("strand"),alt);
                    long start=Long.parseLong(value(fields,index.get("start"),alt)),end=Long.parseLong(value(fields,index.get("end"),alt));
                    String id=String.join(":","IR",base,chrom,Long.toString(start),Long.toString(end),strand,ec);
                    var out=new ArrayList<String>(header.size());
                    for (String name:metadata) out.add(switch(name) {
                        case "majiq_ir_id" -> id;
                        case "gene_id_base" -> base;
                        case "ec_idx" -> ec;
                        default -> value(fields,index.get(name),alt);
                    });
                    for (int pos:selected) {
                        String psi=value(fields,pos,alt);
                        if (Set.of("","NA","NaN","nan").contains(psi)) psi="";
                        else {
                            double number=Double.parseDouble(psi);
                            if (!Double.isFinite(number) || number<0 || number>1) throw new IOException("Invalid PSI for "+id+" in "+names.get(pos));
                        }
                        out.add(psi);
                    }
                    writer.write(String.join("\t",out)); writer.newLine(); retained++;
                }
                sourceRow++;
            }
            return retained;
        }
    }
}
