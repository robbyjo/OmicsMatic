/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonObject;
import htsjdk.samtools.util.IntervalTree;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Half-open interval matching between labeled accessibility peaks and a motif database universe. */
final class PyCisTargetMap {
    private static final String HELP = """
            pycistarget map --regions SETS.tsv[.gz] --database DATABASE.bed[.gz] --out NEW [--fraction 0.4]
            SETS.tsv has collection, set, chrom, start and end columns. Database BED has at least three
            columns. Supply the same genome build and chromosome naming in both files.
            A pair passes when its overlap covers strictly more than the fraction of either interval.
            Outputs preserve input rows, including repeated and unmapped regions.
            """;

    private record Peak(String chrom,int start,int end) {
        String id() { return chrom+":"+start+"-"+end; }
    }
    private record Group(String collection,String set) {}
    private static final class Counts { long input, mapped, pairs; }

    private PyCisTargetMap() {}

    static int run(String[] raw,PrintStream out,PrintStream err) {
        if (raw.length==1 || Arrays.asList(raw).contains("--help")) { out.print(HELP); return 0; }
        try {
            var args=FollowupSupport.options(Arrays.copyOfRange(raw,1,raw.length),Set.of("regions","database","fraction","out"));
            FollowupSupport.required(args,"out");
            var code=new int[]{0};
            FollowupSupport.transaction(args,"pycistarget-map",(stage,manifest)->{
                Path products=Files.createDirectory(stage.resolve("products"));
                var warnings=new ArrayList<String>();
                try {
                    double fraction=Double.parseDouble(args.getOrDefault("fraction","0.4"));
                    if (!(fraction>=0 && fraction<=1)) throw new IOException("--fraction must be in [0,1]");
                    var db=new HashMap<String,IntervalTree<Boolean>>();
                    long dbRows=index(db,Path.of(FollowupSupport.required(args,"database")));
                    var counts=map(Path.of(FollowupSupport.required(args,"regions")),db,fraction,products);
                    long matched=counts.values().stream().mapToLong(c->c.mapped).sum();
                    long input=counts.values().stream().mapToLong(c->c.input).sum();
                    if (matched!=input) warnings.add((input-matched)+" input rows had no qualifying database overlap. "
                            +"Inspect unmapped.tsv and verify the genome build, chromosome names and overlap fraction.");
                    long empty=counts.values().stream().filter(c->c.mapped==0).count();
                    if (empty>0) warnings.add(empty+" region sets had no qualifying pairs. Their zero counts are retained in sets.tsv. "
                            +"The tested upstream 1.0a2 target_to_query helper can raise an error on an entirely empty overlap result. "
                            +"Review these sets before running the original enrichment.");
                    manifest.put("fraction",fraction);
                    manifest.put("database_regions",dbRows);
                    manifest.put("input_rows",input);
                    manifest.put("mapped_input_rows",matched);
                    manifest.put("mapping_pairs",counts.values().stream().mapToLong(c->c.pairs).sum());
                    manifest.put("region_sets",counts.size());
                } catch (NoSuchFileException e) {
                    code[0]=3;
                    warnings.add("SKIP3. Restore the missing file "+e.getFile()+" and retry in a new directory.");
                } catch (Exception e) {
                    code[0]=2;
                    warnings.add("FAIL2. "+e.getMessage()+". Check the named inputs and retry in a new directory.");
                }
                if (code[0]!=0) FollowupSupport.removeTree(products);
                String state=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                var status=new JsonObject();
                status.addProperty("status",state);
                status.addProperty("exit_code",code[0]);
                WarpExomeData.write(stage.resolve("analysis-status.json"),status);
                if (!warnings.isEmpty()) {
                    Files.writeString(stage.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
                    for (String msg:warnings) err.println(msg);
                }
                manifest.put("analysis_status",state);
            });
            if (code[0]==0) out.println("Wrote region mappings and per-set totals under products/.");
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Run pycistarget map --help.");
            return 2;
        }
    }

    private static Peak peak(String chrom,String start,String end,long line) throws IOException {
        int left,right;
        try { left=Integer.parseInt(start); right=Integer.parseInt(end); }
        catch (NumberFormatException e) { throw new IOException("Expected integer coordinates at row "+line); }
        if (chrom.isBlank() || chrom.chars().anyMatch(Character::isWhitespace) || left<0 || right<=left)
            throw new IOException("Expected a chromosome and a positive-width half-open interval at row "+line);
        return new Peak(chrom,left,right);
    }

    private static long index(Map<String,IntervalTree<Boolean>> db,Path file) throws IOException {
        long line=0,rows=0;
        try (var reader=FollowupSupport.textReader(file)) {
            String s;
            while ((s=reader.readLine())!=null) {
                line++;
                if (s.isBlank() || s.startsWith("#") || s.startsWith("track ") || s.startsWith("browser ")) continue;
                String[] f=s.split("\t",4);
                if (f.length<3) throw new IOException("Expected three BED columns on line "+line);
                Peak p=peak(f[0],f[1],f[2],line);
                var tree=db.computeIfAbsent(p.chrom,ignored->new IntervalTree<>());
                // HTSJDK indexes one-based closed coordinates. BED end already has the correct inclusive value here.
                if (tree.put(p.start+1,p.end,Boolean.TRUE)!=null)
                    throw new IOException("Duplicate database coordinate "+p.id()+" at line "+line);
                rows++;
            }
        }
        if (rows==0) throw new IOException("The database BED contains no intervals");
        return rows;
    }

    private static String label(CSVRecord row,String column) throws IOException {
        String s=row.get(column);
        if (s.isBlank() || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Missing or invalid "+column+" at region row "+row.getRecordNumber());
        return s;
    }

    private static Map<Group,Counts> map(Path regions,Map<String,IntervalTree<Boolean>> db,double fraction,Path products) throws IOException {
        var counts=new LinkedHashMap<Group,Counts>();
        var format=CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var reader=FollowupSupport.textReader(regions); var csv=format.parse(reader);
             var hits=Files.newBufferedWriter(products.resolve("mappings.tsv"));
             var missing=Files.newBufferedWriter(products.resolve("unmapped.tsv"))) {
            var header=csv.getHeaderNames();
            if (new HashSet<>(header).size()!=header.size() || !header.containsAll(List.of("collection","set","chrom","start","end")))
                throw new IOException("Expected unique columns including collection, set, chrom, start and end");
            FollowupSupport.row(hits,new String[]{"collection","set","input_row","target_region","database_region","overlap_bp","target_fraction","database_fraction"});
            FollowupSupport.row(missing,new String[]{"collection","set","input_row","target_region"});
            for (var row:csv) {
                if (!row.isConsistent()) throw new IOException("Wrong field count at region row "+row.getRecordNumber());
                Group group=new Group(label(row,"collection"),label(row,"set"));
                Counts c=counts.computeIfAbsent(group,k->new Counts());
                c.input++;
                Peak query=peak(row.get("chrom"),row.get("start"),row.get("end"),row.getRecordNumber());
                String id=query.id(),number=Long.toString(row.getRecordNumber());
                var tree=db.get(query.chrom);
                boolean found=false;
                if (tree!=null) for (var it=tree.overlappers(query.start+1,query.end);it.hasNext();) {
                    var node=it.next();
                    int left=node.getStart()-1, right=node.getEnd();
                    int overlap=Math.min(query.end,right)-Math.max(query.start,left);
                    double targetPart=(double)overlap/(query.end-query.start), databasePart=(double)overlap/(right-left);
                    if (targetPart<=fraction && databasePart<=fraction) continue;
                    found=true;
                    c.pairs++;
                    FollowupSupport.row(hits,new String[]{group.collection,group.set,number,id,query.chrom+":"+left+"-"+right,
                            Integer.toString(overlap),Double.toString(targetPart),Double.toString(databasePart)});
                }
                if (found) c.mapped++;
                else FollowupSupport.row(missing,new String[]{group.collection,group.set,number,id});
            }
        }
        if (counts.isEmpty()) throw new IOException("The region table contains no data rows");
        try (var writer=Files.newBufferedWriter(products.resolve("sets.tsv"))) {
            FollowupSupport.row(writer,new String[]{"collection","set","input_rows","mapped_rows","unmapped_rows","mapping_pairs"});
            for (var e:counts.entrySet()) {
                Counts c=e.getValue();
                FollowupSupport.row(writer,new String[]{e.getKey().collection,e.getKey().set,Long.toString(c.input),
                        Long.toString(c.mapped),Long.toString(c.input-c.mapped),Long.toString(c.pairs)});
            }
        }
        return counts;
    }
}
