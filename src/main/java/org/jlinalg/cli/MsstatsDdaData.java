/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** One light label and a single fraction, with explicit raw run and subject identities. */
final class MsstatsDdaData {
    record Run(String id,String group,String subject) {}
    record Feature(String protein,String peptide,String transition) {
        String id() { return peptide+"_"+transition; }
    }

    final List<Run> runs;
    final List<Feature> features;
    final double[][] intensity, log;
    final Map<String,Integer> groupSize=new HashMap<>();
    final int sourceRows, dropped;
    final String fraction;
    private static final String[] COLUMNS={"ProteinName","PrecursorCharge","FragmentIon",
            "ProductCharge","IsotopeLabelType","Condition","BioReplicate","Run","Intensity"};

    private static String field(CSVRecord row,String column) throws IOException {
        String value=PhmTables.field(row,column);
        if (!value.equals(value.strip()) || value.matches("(?s).*[\\r\\n\\t].*"))
            throw new IOException("Padded or multiline field "+column+" at row "+row.getRecordNumber());
        return value;
    }

    private static String id(CSVRecord row,String column) throws IOException {
        String value=field(row,column);
        if (value.equals("NA")) throw new IOException("Missing "+column+" at row "+row.getRecordNumber());
        return value;
    }

    private static Comparator<String> order(Set<String> ids) {
        if (ids.stream().allMatch(s->s.matches("0|[1-9][0-9]{0,17}")))
            return Comparator.comparingLong(Long::parseLong);
        return Comparator.naturalOrder();
    }

    MsstatsDdaData(Path path,List<String> warnings) throws IOException {
        var roster=new HashMap<String,Run>();
        var values=new HashMap<Feature,Map<String,Double>>();
        var owners=new HashMap<String,Feature>();
        var groups=new HashSet<String>();
        var subjects=new HashSet<String>();
        var fractions=new HashSet<String>();
        int rows=0, low=0;
        long capacity=Math.min(20_000_000L,Runtime.getRuntime().maxMemory()/512);
        try (var table=PhmTables.open(path,COLUMNS)) {
            var header=table.getHeaderNames();
            if (header.contains("PeptideSequence")==header.contains("PeptideModifiedSequence"))
                throw new IOException("Specify exactly one peptide sequence column");
            String sequence=header.contains("PeptideSequence") ? "PeptideSequence" : "PeptideModifiedSequence";
            for (var row:table) {
                if (++rows>capacity)
                    throw new IOException("DDA input exceeds the memory budget. Increase Java heap or run msstats dda");
                if (!field(row,"IsotopeLabelType").equals("L"))
                    throw new IOException("Native DDA accepts light label L only. Use msstats dda for labeled data");
                if (header.contains("Fraction") && fractions.add(id(row,"Fraction")) && fractions.size()>1)
                    throw new IOException("Multiple fractions need the original msstats dda workflow");
                var run=new Run(id(row,"Run"),id(row,"Condition"),id(row,"BioReplicate"));
                var prior=roster.putIfAbsent(run.id,run);
                if (prior!=null && !prior.equals(run))
                    throw new IOException("Run "+run.id+" has inconsistent condition or subject labels");
                groups.add(run.group);
                subjects.add(run.subject);
                var feature=new Feature(id(row,"ProteinName"),
                        id(row,sequence)+"_"+field(row,"PrecursorCharge"),
                        field(row,"FragmentIon")+"_"+field(row,"ProductCharge"));
                Feature owner=owners.putIfAbsent(feature.id(),feature);
                if (owner!=null && !owner.equals(feature))
                    throw new IOException("Ambiguous or shared feature "+feature.id()+". Check peptide ownership");
                String raw=field(row,"Intensity");
                double v=raw.equals("NA") ? Double.NaN : PhmTables.number(row,"Intensity");
                if (v<1) { low++; v=1; }
                if (values.computeIfAbsent(feature,k->new HashMap<>()).putIfAbsent(run.id,v)!=null)
                    throw new IOException("Duplicate feature "+feature.id()+" in run "+run.id);
            }
        }
        sourceRows=rows;
        fraction=fractions.isEmpty() ? "1" : fractions.iterator().next();
        if (roster.size()<2) throw new IOException("Supply at least two distinct MS runs");
        runs=roster.values().stream().sorted(Comparator.comparing(Run::group,order(groups))
                .thenComparing(Run::subject,order(subjects)).thenComparing(Run::id,order(roster.keySet()))).toList();
        for (Run run:runs) groupSize.merge(run.group,1,Integer::sum);
        // MSstatsBalancedDesign removes features with <=2 intensities above 1
        // before filling absent run/feature combinations with NA.
        features=values.keySet().stream().filter(f->values.get(f).values().stream()
                .filter(v->v>1).count()>2).sorted(Comparator.comparing(Feature::protein)
                        .thenComparing(Feature::id)).toList();
        dropped=values.size()-features.size();
        if (features.isEmpty()) throw new IOException("No features have intensity >1 in at least three runs");
        if ((long)runs.size()*features.size()>capacity)
            throw new IOException("Balanced feature table exceeds memory budget. Check run labels or increase heap");
        intensity=new double[runs.size()][features.size()];
        log=new double[runs.size()][features.size()];
        int filled=0;
        for (int f=0;f<features.size();f++) {
            var byRun=values.get(features.get(f));
            filled+=runs.size()-byRun.size();
            for (int r=0;r<runs.size();r++) {
                double v=byRun.getOrDefault(runs.get(r).id,Double.NaN);
                intensity[r][f]=v;
                log[r][f]=Math.log(v)/Math.log(2);
            }
        }
        if (filled>0) warnings.add("Balanced "+filled+" absent feature/run pairs as missing. Check the run design.");
        if (dropped>0) warnings.add("Excluded "+dropped+" features with fewer than three intensities above one.");
        if (low>0) warnings.add("Set "+low+" input intensities below one to one before taking log2. Verify intensity units.");
    }

    double normalize(String method) throws IOException {
        int nf=features.size(), nr=runs.size();
        if (method.equals("quantile")) {
            MsstatsPolish.normalizeRanks(log);
        } else if (method.equals("equalizeMedians")) {
            double[] medians=new double[nr];
            double[] work=new double[nf];
            for (int r=0;r<nr;r++) {
                int n=0;
                for (double v:log[r]) if (!Double.isNaN(v)) work[n++]=v;
                if (n==0) throw new IOException("Run "+runs.get(r).id+" has no measured intensities for median normalization");
                medians[r]=MsstatsPolish.median(work,n);
            }
            double center=MsstatsPolish.median(medians.clone(),nr);
            for (int r=0;r<nr;r++) for (int f=0;f<nf;f++)
                log[r][f]=log[r][f]-medians[r]+center;
        } else if (!method.equals("none")) {
            throw new IOException("Select --normalization none, equalizeMedians or quantile");
        }
        double[] ranked=new double[Math.multiplyExact(nr,nf)];
        int n=0;
        for (int r=0;r<nr;r++) for (int f=0;f<nf;f++) {
            if (intensity[r][f]==1 || log[r][f]<0) log[r][f]=0;
            if (intensity[r][f]>1) ranked[n++]=log[r][f];
        }
        Arrays.sort(ranked,0,n);
        double q1=MsstatsPolish.quantile(ranked,n,.25);
        double q3=MsstatsPolish.quantile(ranked,n,.75);
        double top=MsstatsPolish.quantile(ranked,n,.999);
        if (q1==q3) throw new IOException("Undefined MSstats censoring cutoff because the log2 IQR is zero");
        return q1-((top-q3)/(q3-q1))*(q3-q1);
    }
}
