/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.FusionMapReport.Row;

/** Ge et al. 2011, report-level support, fuzzy groups and seed normalization. */
final class FusionMapScoring {
    private FusionMapScoring() {}
    private static final Set<String> FORWARD=Set.of("GT-AG","GC-AG","AT-AC");
    private static final Set<String> REVERSE=Set.of("CT-AC","CT-GC","GT-AT");
    private static final Set<String> CANONICAL=Set.of("CanonicalPattern[Major]",
            "CanonicalPattern[Minor]","CanonicalPattern");

    record Scale(long mapped,long length) {
        String srpkm(long seeds) {
            return mapped==0 ? "" : Double.toString((double)seeds*1e9/((double)mapped*length));
        }
    }

    private static long value(Map<String,String> options,String key,long min,long max) {
        String text=options.get(key);
        if (text!=null && !text.isEmpty() && text.chars().allMatch(c->c>='0' && c<='9')) {
            try {
                long n=Long.parseLong(text);
                if (n>=min && n<=max) return n;
            } catch (NumberFormatException ignored) { }
        }
        throw new IllegalArgumentException("Supply an integer --"+key+" in "+min+".."+max);
    }

    static Scale scale(Map<String,String> options) {
        if (Collections.disjoint(options.keySet(),List.of("read-length","anchor","mapped-reads","mismatches")))
            return new Scale(0,0);
        long length=value(options,"read-length",2,Integer.MAX_VALUE);
        long anchor=options.containsKey("anchor")?value(options,"anchor",1,Integer.MAX_VALUE):25;
        if (length<2*anchor)
            throw new IllegalArgumentException("Read length must be at least twice the minimum anchor");
        long mismatches=value(options,"mismatches",0,length);
        long mapped=value(options,"mapped-reads",1,Long.MAX_VALUE);
        return new Scale(mapped,length-2*anchor+1+2*mismatches);
    }

    private static Map<String,Long> totals(FusionMapReport table,Scale scale) {
        var m=new TreeMap<String,Long>();
        m.put("input_rows",(long)table.rows().size());
        m.put("output_rows",0L);
        if (scale.mapped!=0) m.put("adjusted_seed_length",scale.length);
        for (String key:List.of("unique_positions_row_sum","seeds","rescued","support"))
            m.put(key,0L);
        for (Row r:table.rows()) {
            m.merge("unique_positions_row_sum",r.unique(),Math::addExact);
            m.merge("seeds",r.seeds(),Math::addExact);
            m.merge("rescued",r.rescued(),Math::addExact);
        }
        m.put("support",Math.addExact(m.get("seeds"),m.get("rescued")));
        return m;
    }

    static Map<String,Long> filter(FusionMapReport table,Path folder,String profile,boolean exclude,
                                   Scale scale,List<String> warnings) throws IOException {
        if (!table.modern() && (exclude || profile.equals("land")))
            throw new IOException("Use a 26-column report for land or --exclude-flagged. "
                    +"The 21-column layout lacks the required annotations");
        var m=totals(table,scale);
        for (String key:List.of("reported_class_disagreements","flagged","canonical","interchromosomal",
                "zero_rescued","excluded")) m.put(key,0L);
        if (!table.modern())
            warnings.add("WARNING. Legacy 21-column report. Keep transcript identifiers as supplied. "
                    +"Splice motifs are checked in both orientations. Confirm gene symbols before comparing callers.");
        if (profile.equals("ge2011"))
            warnings.add("WARNING. Historical support and distance rules applied to existing rows. "
                    +"Verify the original parameters before interpreting exclusions.");
        try (var scores=Files.newBufferedWriter(folder.resolve("scores.tsv"));
             var out=Files.newBufferedWriter(folder.resolve("FusionDetection.FusionReport.Table.txt"))) {
            out.write(table.header()+"\n");
            scores.write("row\tid\tunique\tseeds\trescued\tsupport\tdistance\tpattern\tcanonical\tsrpkm\tdecision\n");
            for (Row r:table.rows()) {
                String[] f=r.fields();
                boolean canonical=FORWARD.contains(r.pattern()) || !table.modern() && REVERSE.contains(r.pattern());
                boolean flagged=table.modern() && !f[25].isEmpty();
                if (flagged) m.merge("flagged",1L,Long::sum);
                if (canonical) m.merge("canonical",1L,Long::sum);
                if (r.rescued()==0) m.merge("zero_rescued",1L,Long::sum);
                if (r.distance()==-1) m.merge("interchromosomal",1L,Long::sum);
                if (table.modern() && !(canonical?CANONICAL.contains(f[20]):"NonCanonicalPattern".equals(f[20])))
                    m.merge("reported_class_disagreements",1L,Long::sum);
                var reasons=new ArrayList<String>();
                if (profile.equals("ge2011")) {
                    if (r.seeds()<1) reasons.add("NO_SEED");
                    if (r.rescued()<1) reasons.add("NO_RESCUE");
                    if (r.unique()<2) reasons.add("FEW_POSITIONS");
                    if (r.distance()>=0 && r.distance()<=5000) reasons.add("SHORT_DISTANCE");
                } else if (profile.equals("land")) {
                    if (!CANONICAL.contains(f[20])) reasons.add("SPLICE_CLASS");
                    if (!f[22].equals("InFrame")) reasons.add("FRAME_CLASS");
                    if (!f[24].equals("Both")) reasons.add("BOUNDARY");
                }
                if (exclude && flagged) reasons.add("FLAGGED");
                if (reasons.isEmpty()) {
                    m.merge("output_rows",1L,Long::sum);
                    out.write(r.line()+"\n");
                } else {
                    m.merge("excluded",1L,Long::sum);
                    for (String reason:reasons)
                        m.merge("excluded_"+reason.toLowerCase(Locale.ROOT),1L,Long::sum);
                }
                scores.write(r.number()+"\t"+r.id()+"\t"+r.unique()+"\t"+r.seeds()+"\t"+r.rescued()
                        +"\t"+Math.addExact(r.seeds(),r.rescued())+"\t"+r.distance()+"\t"+r.pattern()
                        +"\t"+canonical+"\t"+scale.srpkm(r.seeds())+"\t"
                        +(reasons.isEmpty()?"KEEP":String.join(",",reasons))+"\n");
            }
        }
        if (m.get("reported_class_disagreements")>0)
            warnings.add(0,"WARNING. Check unrecognized splice classes or disagreements with the motif. "
                    +"The land filter uses the reported class. No labels were corrected.");
        if (m.get("flagged")>0 && !exclude)
            warnings.add("WARNING. Report flags are preserved. Review Filter or add --exclude-flagged to reject all flags.");
        if (m.get("excluded")>0)
            warnings.add("WARNING. Some events were excluded. Check every reason in scores.tsv.");
        return m;
    }

    private static Map<String,List<Row>> readGroups(FusionMapReport table,Path file) throws IOException {
        var remaining=new HashMap<String,Row>();
        for (Row r:table.rows()) remaining.put(r.id(),r);
        var groups=new LinkedHashMap<String,List<Row>>();
        try (var reader=FollowupSupport.textReader(file)) {
            if (!"group\tfusion_id".equals(reader.readLine()))
                throw new IOException("Use the two tab-separated columns group and fusion_id");
            String line;
            int n=1;
            while ((line=reader.readLine())!=null) {
                n++;
                String[] f=line.split("\t",-1);
                if (f.length!=2 || f[0].isBlank() || !f[0].equals(f[0].strip())
                        || f[0].chars().anyMatch(Character::isISOControl) || line.indexOf('\ufffd')>=0)
                    throw new IOException("Invalid group membership at line "+n);
                Row row=remaining.remove(f[1]);
                if (row==null)
                    throw new IOException("Unknown or repeated fusion ID in group file at line "+n);
                var members=groups.computeIfAbsent(f[0],k->new ArrayList<>());
                if (!members.isEmpty()) {
                    var first=members.get(0);
                    if (!first.chrA().equals(row.chrA()) || !first.chrB().equals(row.chrB())
                            || !first.strand().equals(row.strand()))
                        throw new IOException("Inconsistent contig pair or strand in group file at line "+n);
                }
                members.add(row);
            }
        }
        if (!remaining.isEmpty())
            throw new IOException("Assign every fusion ID to exactly one group. Unassigned IDs "+remaining.size());
        return groups;
    }

    static Map<String,Long> aggregate(FusionMapReport table,Path file,Path folder,Scale scale,List<String> warnings)
            throws IOException {
        var groups=readGroups(table,file);
        var m=totals(table,scale);
        m.put("groups",(long)groups.size());
        m.put("ties",0L);
        var order=Comparator.comparingLong(Row::seeds).thenComparingLong(Row::rescued);
        try (var out=Files.newBufferedWriter(folder.resolve("groups.tsv"));
             var detail=Files.newBufferedWriter(folder.resolve("members.tsv"))) {
            out.write("group\trows\tseeds\trescued\tsupport\trepresentative\tstatus\tsrpkm\n");
            detail.write("group\trow\tid\tseeds\trescued\ttop\tchromosome1\tposition1\tchromosome2\tposition2\tstrand\n");
            for (var entry:groups.entrySet()) {
                var g=entry.getKey();
                var rows=entry.getValue();
                Row best=Collections.max(rows,order);
                long seed=0,rescue=0;
                int tied=0;
                for (var r:rows) {
                    boolean top=order.compare(r,best)==0;
                    if (top) tied++;
                    seed=Math.addExact(seed,r.seeds());
                    rescue=Math.addExact(rescue,r.rescued());
                    detail.write(g+"\t"+r.number()+"\t"+r.id()+"\t"+r.seeds()+"\t"+r.rescued()+"\t"+top
                            +"\t"+r.chrA()+"\t"+r.posA()+"\t"+r.chrB()+"\t"+r.posB()+"\t"+r.strand()+"\n");
                }
                boolean tie=tied>1;
                m.merge(tie?"ties":"output_rows",1L,Long::sum);
                out.write(g+"\t"+rows.size()+"\t"+seed+"\t"+rescue+"\t"+Math.addExact(seed,rescue)
                        +"\t"+(tie?"":best.id())+"\t"+(tie?"TIE":"RESOLVED")+"\t"+scale.srpkm(seed)+"\n");
            }
        }
        warnings.add("WARNING. Use only verified fuzzy groups with disjoint supporting reads. "
                +"The counts cannot detect reused reads or recover distinct positions across cuts.");
        if (m.get("ties")>0)
            warnings.add(0,"WARNING. TIE groups have no representative. Review all top rows in members.tsv.");
        return m;
    }
}
