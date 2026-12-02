/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import static org.jlinalg.cli.FollowupSupport.*;

final class HaploRegToolsCli {
    private HaploRegToolsCli() {}
    static final String HEADER="chr\tpos_hg38\tr2\tD'\tis_query_snp\trsID\tref\talt\tAFR\tAMR\tASN\tEUR\tGERP_cons\tSiPhy_cons\tChromatin_States\tChromatin_States_Imputed\tChromatin_Marks\tDNAse\tProteins\teQTL\tgwas\tgrasp\tMotifs\tGENCODE_id\tGENCODE_name\tGENCODE_direction\tGENCODE_distance\tRefSeq_id\tRefSeq_name\tRefSeq_direction\tRefSeq_distance\tdbSNP_functional_annotation\tquery_snp_rsid";
    private record Position(String chrom,long base) {}
    private record Pair(String first,String second) {}
    private record Ld(String r2,String dprime) {}
    private record Count(int rows,int prefixes,int missingCoordinates) {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.println(help()); return 0; }
        try {
            var o=options(args,Set.of("ids","input","population","r2","pairs","allow-network","snapshot","snapshot-sha256","epigenomes","timeout","out"));
            int[] code={0};
            transaction(o,"haploreg", (dir,manifest)->{
                String state;
                try {
                    boolean findings=lookup(o,dir,manifest);
                    state=findings?"completed-with-warnings":"completed";
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    boolean unavailable=e instanceof HaploRegSource.Unavailable;
                    code[0]=unavailable?3:2;
                    state=unavailable?"skipped-dependency-unavailable":"failed";
                    manifest.put("error",String.valueOf(e.getMessage()));
                    for (String n:List.of("source","queries.tsv","results.tsv","genes.tsv","chromatin.tsv","pairs.tsv")) {
                        Path p=dir.resolve(n);
                        if (Files.exists(p)) Files.move(p,Files.createDirectories(dir.resolve("partial")).resolve(n));
                    }
                    Files.writeString(dir.resolve("WARNINGS.md"),"# "+(unavailable?"ANALYSIS SKIPPED":"ANALYSIS FAILED")+"\n\n"+e.getMessage()+"\n\n"
                        +(unavailable?"Supply a complete matching --snapshot, or enable access to Broad with --allow-network true for approved identifiers. If access is unavailable, skip the lookup."
                          :"Check rsIDs, request settings, source header, record structure and snapshot hashes. Rerun to a new output directory after correcting the cause.")+"\n");
                }
                manifest.put("analysis_status",state);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+state+"\"}\n");
            });
            Path dest=Path.of(o.get("out"));
            if (Files.exists(dest.resolve("WARNINGS.md"))) err.println("HAPLOREG: read "+dest.resolve("WARNINGS.md")+" for findings and required actions.");
            if (code[0]==0) out.println("HaploReg results: "+dest);
            return code[0];
        } catch (Exception e) { err.println("haploreg: "+e.getMessage()); return 2; }
    }

    private static boolean lookup(Map<String,String> o,Path dir,Map<String,Object> manifest) throws Exception {
        if (o.containsKey("ids")==o.containsKey("input")) throw new IOException("Choose --ids or --input (one rsID per line).");
        var ids=new LinkedHashSet<String>();
        List<String> values;
        if (o.containsKey("input")) {
            Path input=Path.of(required(o,"input"));
            if (Files.size(input)>4194304) throw new IOException("Identifier file exceeds 4 MiB.");
            values=Files.readAllLines(input);
        } else values=List.of(required(o,"ids").split(",",-1));
        for (String value:values) {
            String id=value.strip();
            if (!id.matches("rs[0-9]+") || !ids.add(id)) throw new IOException("Invalid or repeated rsID: "+id);
        }
        if (ids.isEmpty() || ids.size()>10000) throw new IOException("Supply 1 to 10000 unique rsIDs.");
        String cutoff=switch(o.getOrDefault("r2","query")) {
            case "query" -> "1.1"; case "0.2","0.20" -> "0.20"; case "0.4","0.40" -> "0.40";
            case "0.6","0.60" -> "0.60"; case "0.8","0.80" -> "0.80"; case "1","1.0","1.00" -> "1";
            default -> throw new IOException("Use --r2 query, 0.2, 0.4, 0.6, 0.8 or 1."); };
        boolean annotations=cutoff.equals("1.1");
        String pop=annotations?o.getOrDefault("population","EUR"):required(o,"population");
        if (!Set.of("AFR","AMR","ASN","EUR").contains(pop)) throw new IOException("Use a 1000 Genomes Phase 1 population: AFR, AMR, ASN or EUR.");
        var pairs=new LinkedHashSet<Pair>();
        if (o.containsKey("pairs")) {
            if (annotations) throw new IOException("Pair lookup requires an LD threshold and population.");
            for (String spec:required(o,"pairs").split(",",-1)) {
                String[] f=spec.split(":",-1);
                if (f.length!=2 || !ids.contains(f[0]) || !ids.contains(f[1]) || f[0].equals(f[1]) || !pairs.add(new Pair(f[0],f[1])))
                    throw new IOException("Use distinct requested rsIDs in each unique ordered pair, e.g. rs1:rs2.");
            }
        }
        var source=new HaploRegSource(o.containsKey("snapshot")?Path.of(o.get("snapshot")):null,bool(o,"allow-network",false),
            integer(o,"timeout",45,1,300),o.get("snapshot-sha256"));
        manifest.put("provider",HaploRegSource.PROVIDER);manifest.put("endpoint",HaploRegSource.ENDPOINT);
        manifest.put("population",pop);manifest.put("ld_threshold_form_value",cutoff);
        Path raw=Files.createDirectory(dir.resolve("source"));
        Map<String,String[]> epigenomes=new HashMap<>();
        if (o.containsKey("epigenomes")) {
            Path mapFile=Path.of(required(o,"epigenomes"));
            if (Files.size(mapFile)>1048576) throw new IOException("Epigenome key exceeds 1 MiB.");
            String before=hash(mapFile);
            try (var map=Files.newBufferedReader(mapFile)) {
                if (!"epigenome_id\tgroup\tmnemonic\tdescription".equals(map.readLine())) throw new IOException("Invalid epigenome key header.");
                for (String line;(line=map.readLine())!=null;) {
                    String[] f=line.split("\\t",-1);
                    if (f.length!=4 || !f[0].matches("E[0-9]{3}") || f[1].isBlank() || epigenomes.putIfAbsent(f[0],f)!=null)
                        throw new IOException("Invalid or repeated epigenome key.");
                }
            }
            if (epigenomes.isEmpty() || !before.equals(hash(mapFile))) throw new IOException("Empty or changed epigenome key.");
            manifest.put("epigenomes_sha256",before);
        }
        var positions=new HashMap<String,Position>();
        var observed=new HashMap<Pair,Ld>();
        var absent=new LinkedHashSet<String>();
        int prefixCount=0,missingCoordinates=0;
        try (var index=writer(raw.resolve("manifest.tsv"),HaploRegSource.MANIFEST);
             var results=writer(dir.resolve("results.tsv"),"query_rsid\tvariant\tchr_hg38\tpos_hg38\tref\talt\trelationship\tr2\tdprime\tAFR\tAMR\tASN\tEUR\tfunctional_annotation");
             var genes=writer(dir.resolve("genes.tsv"),"query_rsid\tvariant\tannotation\tgene_id\tgene_name\tdirection_code\tdistance_bp");
             var states=writer(dir.resolve("chromatin.tsv"),"query_rsid\tvariant\tannotation\tepigenome_id\tvalue\tgroup\tmnemonic\tdescription");
             var queries=writer(dir.resolve("queries.tsv"),"query_rsid\tstatus\treturned_records")) {
            for (String id:ids) {
                Path payload=raw.resolve(id+".tsv");
                source.fetch(id,pop,cutoff,payload);
                row(index,new String[]{id,pop,cutoff,HaploRegSource.PROVIDER,hash(payload)});
                Count count=parse(id,annotations,cutoff,payload,pairs,positions,observed,epigenomes,results,genes,states);
                prefixCount+=count.prefixes();
                missingCoordinates+=count.missingCoordinates();
                boolean present=positions.containsKey(id);
                if (!present) absent.add(id);
                row(queries,new String[]{id,present?"found":"query-record-not-returned",Integer.toString(count.rows())});
            }
        }
        int missingPairs=0;
        if (!pairs.isEmpty()) try (var w=writer(dir.resolve("pairs.tsv"),"query_rsid\tpartner_rsid\tpopulation\tminimum_r2\tstatus\tr2\tdprime\tdistance_hg38_bp")) {
            for (Pair pair:pairs) {
                Ld ld=observed.get(pair);
                Position a=positions.get(pair.first()),b=positions.get(pair.second());
                Long distance=a!=null && b!=null && a.base()>0 && b.base()>0 && a.chrom().equals(b.chrom())?Math.abs(a.base()-b.base()):null;
                String status;
                if (ld!=null) status="reported";
                else if (a==null || b==null) status="query-record-unavailable";
                else if (a.base()==0 || b.base()==0) status="coordinates-unavailable";
                else if (distance==null) status="different-chromosomes";
                else if (distance>250000) status="not-returned-over-250kb-on-hg38";
                else status="not-returned-at-threshold";
                if (ld==null) missingPairs++;
                row(w,new String[]{pair.first(),pair.second(),pop,cutoff,status,ld==null?"":ld.r2(),ld==null?"":ld.dprime(),distance==null?"":distance.toString()});
            }
        }
        manifest.put("source_manifest_sha256",hash(raw.resolve("manifest.tsv")));manifest.put("array_prefixed_chromosome_rows",prefixCount);
        manifest.put("missing_hg38_coordinate_rows",missingCoordinates);
        if (!absent.isEmpty() || missingPairs>0 || prefixCount>0 || missingCoordinates>0) {
            var msg=new StringBuilder("# HAPLOREG FINDINGS\n\n");
            if (!absent.isEmpty()) msg.append("Query records missing for ").append(String.join(", ",absent)).append(". Check rsID history and the HaploReg data release.\n\n");
            if (missingPairs>0) msg.append(missingPairs).append(" pair(s) lacked a reported LD value. Leave r² and D′ missing. Check the population, threshold and reference window, or compute LD from an appropriate genotype panel.\n\n");
            if (prefixCount>0) msg.append("The Broad text export prefixed ").append(prefixCount).append(" chromosome field(s) with the literal Array. The chromosome column removes that prefix. The source files retain the exact provider bytes.\n");
            if (missingCoordinates>0) msg.append("\n").append(missingCoordinates).append(" returned record(s) lack both hg38 coordinates. Keep their variant and LD evidence, and verify mapping before coordinate-based analysis.\n");
            Files.writeString(dir.resolve("WARNINGS.md"),msg);
            return true;
        }
        return false;
    }

    private static BufferedWriter writer(Path p,String header) throws IOException {
        var w=Files.newBufferedWriter(p); w.write(header); w.write('\n'); return w;
    }

    private static Count parse(String id,boolean annotations,String cutoff,Path input,Set<Pair> pairs,Map<String,Position> positions,
            Map<Pair,Ld> observed,Map<String,String[]> epigenomes,BufferedWriter results,BufferedWriter genes,BufferedWriter states) throws IOException {
        int rows=0,prefixes=0,missingCoordinates=0;
        var seen=new HashSet<String>();
        try (var r=Files.newBufferedReader(input)) {
            if (!HEADER.equals(r.readLine())) throw new IOException("Unexpected Broad text header for "+id+". Inspect the retained response.");
            for (String line;(line=r.readLine())!=null;) {
                if (line.isEmpty()) continue;
                String[] c=line.split("\\t",-1);
                if (c.length!=33 || !c[32].equals(id) || c[5].isBlank() || !seen.add(c[5])) throw new IOException("Unexpected or duplicate source row for "+id);
                String chrom=c[0];
                if (chrom.startsWith("Array")) { chrom=chrom.substring(5);prefixes++; }
                boolean unmapped=chrom.isEmpty() && c[1].isEmpty();
                long pos=unmapped?0:Long.parseLong(c[1]);
                if ((!unmapped && (!chrom.matches("(?:[1-9]|1[0-9]|2[0-2]|X|Y|M|MT)") || pos<1)) || c[6].isEmpty() || c[7].isEmpty())
                    throw new IOException("Unrecognized chromosome, coordinate or alleles for "+c[5]);
                if (unmapped) missingCoordinates++;
                boolean self=c[5].equals(id);
                if (annotations && !self || !annotations && !c[4].equals(self?"1":"0")) throw new IOException("Conflicting query identity in "+id);
                if (!annotations) {
                    double r2=finite(c[2],"r2"), dp=finite(c[3],"D prime");
                    if (r2<Double.parseDouble(cutoff) || r2>1 || Math.abs(dp)>1) throw new IOException("Invalid LD at requested threshold for "+c[5]);
                }
                if (self) positions.put(id,new Position(chrom,pos));
                Pair pair=new Pair(id,c[5]);
                if (pairs.contains(pair)) observed.put(pair,new Ld(c[2],c[3]));
                row(results,new String[]{id,c[5],chrom,c[1],c[6],c[7],self?"queried":"proxy",annotations?"":c[2],annotations?"":c[3],c[8],c[9],c[10],c[11],c[31]});
                for (int i:new int[]{23,27}) row(genes,new String[]{id,c[5],i==23?"GENCODE":"RefSeq",c[i],c[i+1],c[i+2],c[i+3]});
                for (int i=14;i<=16;i++) {
                    if (c[i].isEmpty() || c[i].equals(".")) continue;
                    for (String token:c[i].split(";")) {
                        String[] f=token.split(",",2);
                        if (f.length!=2 || !f[0].matches("E[0-9]{3}") || f[1].isBlank()) throw new IOException("Unrecognized epigenome annotation: "+token);
                        String[] labels=epigenomes.get(f[0]);
                        if (!epigenomes.isEmpty() && labels==null) throw new IOException("Missing epigenome label for "+f[0]);
                        row(states,new String[]{id,c[5],switch(i){case 14->"core15";case 15->"imputed25";default->"marks";},f[0],f[1],
                            labels==null?"":labels[1],labels==null?"":labels[2],labels==null?"":labels[3]});
                    }
                }
                rows++;
            }
        }
        return new Count(rows,prefixes,missingCoordinates);
    }
    static String help() { return """
        haploreg --ids rs6751481,rs74258942 | --input RSIDS.txt --out NEW_DIR
          --allow-network true | --snapshot SOURCE_DIR [--snapshot-sha256 SHA256]
          [--r2 query|0.2|0.4|0.6|0.8|1 --population AFR|AMR|ASN|EUR]
          [--pairs QUERY:PARTNER,...] [--epigenomes EPIGENOME_KEY.tsv] [--timeout 45]
        Queries the Broad HaploReg v4.2 service, or reads saved responses offline.
        Network access sends the listed rsIDs to Broad. It is disabled by default.
        Results include GRCh38 positions, gene distances, chromatin states and optional population LD.
        Inspect queries.tsv, pairs.tsv and WARNINGS.md for missing variants or unreported pairs.
        """; }
}
