/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.*;
import org.apache.commons.math3.linear.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Quantitative measurement tables upstream of protein-groups. No spectral identification. */
final class ReporterQuantCli {
    private ReporterQuantCli() {}
    private static final String HELP="""
            reporter-quant tmt --input peaks.tsv --assignments spectra.tsv --proteins groups.tsv
              --correction lot.tsv --basis total|relative --min-pif FRACTION --out NEW
            reporter-quant ibaq --input measurements.tsv --proteins groups.tsv --out NEW
            reporter-quant ibaq-evidence --input evidence.txt --proteins proteinGroups.txt --out NEW
              --mqpar mqpar.xml --parameters parameters.txt
              or --assignment unique|razor --charge all|lowest-ge2|ge2-or-one
              [--peptides peptides.txt] [--compare reported] [--zero-count fail|missing]
            Unique requires --peptides. Uses explicit iBAQ peptides and global counterpart exclusions.
            ge2-or-one selects the lowest positive signal charge >=2, falling back to 1 if necessary.
            Zero counts fail by default. Use missing to preserve their signals and mark iBAQ as NA.
            See docs/literature/ibaq/evidence.md. Keep original study values.
            reporter-quant ibaq-counts --proteins groups.tsv --fasta reference.fasta[.gz] --out NEW
            With --fasta in ibaq or ibaq-counts, supply --enzyme trypsin|trypsin-p --min-length 6|7.
            Count occurrences through 30 residues. Use --group-policy leading for multi-ID groups.
            TMT10 single plex, prepared MS2 centroids, nearest positive peak within 0.003 Da.
            Supply the actual lot factors and PIF cutoff. For iBAQ supply observable_peptides or --fasta.
            Feed protein-groups.tsv into protein-groups with a separate design table.
            SKIP3 restore missing files. FAIL2 check units, IDs and table schemas.
            See docs/literature/reporter-quant.md. No MaxQuant, search or protein inference.""";

    private static final String ID="Protein IDs";
    private static final List<String> FLAGS=List.of("Reverse","Potential contaminant","Only identified by site");
    private static final String UNIQUE="Unique peptides";
    private static final List<String> CHANNELS=List.of("126","127N","127C","128N","128C",
            "129N","129C","130N","130C","131");
    private static final String[] OFFSETS={"minus2","minus1","plus1","plus2"};
    // TMT10plex channels and isotope destinations in OpenMS 3.4.1 TMTTenPlexQuantitationMethod.
    private static final int[][] DEST={{-1,-1,2,4},{-1,-1,3,5},{-1,0,4,6},{-1,1,5,7},{0,2,6,8},
            {1,3,7,9},{2,4,8,-1},{3,5,9,-1},{4,6,-1,-1},{5,7,-1,-1}};
    private static final double[] MASS={126.127726,127.124761,127.131081,128.128116,128.134436,
            129.131471,129.137790,130.134825,130.141145,131.138180};
    private static final BigDecimal TOL=new BigDecimal("0.003");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) { out.println(HELP); out.print(MaxQuantWorkflow.HELP); return 0; }
        if (args[0].equals("mqpar")) return MaxQuantWorkflow.run(Arrays.stream(args).skip(1)
                .filter(s->!s.equals("--no-config") && !s.equals("--no-log")).toArray(String[]::new),out,err);
        try {
            var keys=switch (args[0]) {
                case "tmt" -> Set.of("input","assignments","proteins","correction","basis","min-pif","out");
                case "ibaq" -> Set.of("input","proteins","fasta","enzyme","min-length","group-policy","out");
                case "ibaq-counts" -> Set.of("proteins","fasta","enzyme","min-length","group-policy","out");
                case "ibaq-evidence" -> Set.of("input","proteins","peptides","assignment","charge","compare","out",
                        "mqpar","parameters","zero-count");
                default -> throw new IOException("Choose tmt, ibaq, ibaq-counts or ibaq-evidence");
            };
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("reporter-quant",args[0],opts,out,err,(dir,m,w)->{
                if (args[0].equals("ibaq-evidence")) {
                    IbaqEvidence.calculate(opts,dir,m,w);
                    return;
                }
                Pin proteins=input(opts,"proteins");
                m.put("proteins_sha256",proteins.sha256());
                boolean countsOnly=args[0].equals("ibaq-counts");
                Path counts=proteins.path();
                if (countsOnly || opts.containsKey("fasta"))
                    counts=IbaqCounts.calculate(opts,proteins.path(),dir,m,w);
                else if (opts.containsKey("min-length") || opts.containsKey("enzyme") || opts.containsKey("group-policy"))
                    throw new IOException("Counting options require --fasta");
                if (!countsOnly) {
                    Pin values=input(opts,"input");
                    m.put("input_sha256",values.sha256());
                    if (args[0].equals("tmt")) tmt(opts,values.path(),proteins.path(),dir,m,w);
                    else ibaq(values.path(),counts,dir,m,w);
                    values.check();
                }
                proteins.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See reporter-quant --help.");
            return 2;
        }
    }

    private static CSVPrinter report(Path dir,String file,String... header) throws IOException {
        var csv=CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve(file+".tsv")));
        if (header.length>0) csv.printRecord((Object[])header);
        return csv;
    }

    private static double nonnegative(String value,String key) throws IOException {
        double x=number(value,key);
        if (x<0) throw new IOException("Negative "+key);
        return x;
    }

    private static double fraction(String value,String key) throws IOException {
        double x=nonnegative(value,key);
        if (x>1) throw new IOException("Use "+key+" as a fraction from 0 through 1");
        return x;
    }

    private static double add(double a,double b) throws IOException {
        double result=a+b;
        if (!Double.isFinite(result)) throw new IOException("Intensity overflow. Check input scale");
        return result;
    }

    private record Measurement(String sample,String id) {}
    private record Quantity(double sum,int contributions) {}

    private static void ibaq(Path values,Path proteins,Path dir,Map<String,Object> m,List<String> warnings)
            throws IOException {
        var denominators=new LinkedHashMap<String,Integer>();
        try (var csv=open(proteins,ID,"observable_peptides")) {
            for (var row:csv) {
                if (denominators.put(field(row,ID),positive(field(row,"observable_peptides"),"observable_peptides"))!=null)
                    throw new IOException("Duplicate protein group at row "+row.getRecordNumber());
            }
        }
        var samples=new LinkedHashSet<String>();
        var seen=new HashSet<Measurement>();
        var sums=new HashMap<String,Map<String,Quantity>>();
        int missing=0;
        try (var csv=open(values,"protein_id","sample","measurement","intensity")) {
            for (var row:csv) {
                String id=field(row,"protein_id"), sample=field(row,"sample"), key=field(row,"measurement");
                if (!denominators.containsKey(id)) throw new IOException("Missing protein metadata at row "+row.getRecordNumber());
                if (sample.equals(ID) || sample.equals("protein_id")) throw new IOException("Reserved sample header "+sample);
                samples.add(sample);
                if (!seen.add(new Measurement(sample,key)))
                    throw new IOException("Repeated measurement in sample at row "+row.getRecordNumber());
                String raw=row.get("intensity");
                if (raw.isBlank() || raw.equals("NA")) { missing++; continue; }
                double intensity=nonnegative(raw,"intensity");
                var rowSums=sums.computeIfAbsent(id,i->new HashMap<>());
                Quantity old=rowSums.getOrDefault(sample,new Quantity(0,0));
                rowSums.put(sample,new Quantity(add(old.sum,intensity),old.contributions+1));
            }
        }
        if (samples.isEmpty()) throw new IOException("No measurement rows");
        int absent=0;
        try (var details=report(dir,"ibaq","protein_id","sample","observed","sum_intensity","observable_peptides","ibaq");
             var result=report(dir,"protein-groups")) {
            result.print(ID);
            result.printRecord(samples);
            for (var entry:denominators.entrySet()) {
                String id=entry.getKey();
                result.print(id);
                for (String sample:samples) {
                    Quantity q=sums.getOrDefault(id,Map.of()).get(sample);
                    if (q==null) absent++;
                    String value=q==null?"NA":Double.toString(q.sum/entry.getValue());
                    result.print(value);
                    details.printRecord(id,sample,q==null?0:q.contributions,q==null?"NA":Double.toString(q.sum),
                            entry.getValue(),value);
                }
                result.println();
            }
        }
        if (missing>0 || absent>0) warnings.add(missing+" missing measurement rows and "+absent+
                " protein/sample pairs without values. Review ibaq.tsv.");
        warnings.add("Check the observable counts and assignments. Downstream protein-groups treats zero as missing.");
        m.put("measurements",seen.size());
        m.put("samples",samples.size());
        m.put("protein_groups",denominators.size());
        m.put("missing_inputs",missing);
    }

    private record Correction(RealMatrix matrix,double tolerance) {}

    private static Correction correction(Path lot,String basis,List<String> warnings) throws IOException {
        if (!Set.of("relative","total").contains(basis)) throw new IOException("Use --basis relative or total");
        double[][] response=new double[10][10];
        boolean[] present=new boolean[10];
        boolean adjusted=false;
        try (var csv=open(lot,"channel","minus2","minus1","plus1","plus2")) {
            for (var row:csv) {
                int source=CHANNELS.indexOf(field(row,"channel"));
                if (source<0 || present[source]) throw new IOException("Use each TMT10 channel exactly once");
                present[source]=true;
                double[] offsets=new double[4];
                double sum=0;
                for (int i=0;i<4;i++) {
                    String raw=field(row,OFFSETS[i]);
                    if (raw.equals("NA") && DEST[source][i]<0) continue;
                    offsets[i]=nonnegative(raw,OFFSETS[i]);
                    if (offsets[i]>100) throw new IOException("Lot percentages cannot exceed 100");
                    sum+=offsets[i];
                }
                if (sum>0) adjusted=true;
                double denominator=basis.equals("relative")?100+sum:100;
                double main=basis.equals("relative")?100:100-sum;
                if (!(main>0)) throw new IOException("No main isotope left. Check lot percentage basis");
                response[source][source]=main/denominator;
                for (int i=0;i<4;i++) {
                    int target=DEST[source][i];
                    if (target>=0) response[target][source]=offsets[i]/denominator;
                }
            }
        }
        for (boolean included:present) if (!included) throw new IOException("Missing correction channel");
        if (!adjusted) warnings.add("All supplied impurities are zero. Verify that the identity response is intended.");
        var matrix=new Array2DRowRealMatrix(response,false);
        var svd=new SingularValueDecomposition(matrix);
        if (svd.getRank()!=10 || svd.getConditionNumber()>1e10)
            throw new IOException("Singular or ill-conditioned correction matrix. Verify the lot and basis");
        return new Correction(matrix,110*Math.ulp(1.0)*svd.getNorm());
    }

    private static final class Group {
        final List<String> metadata=new ArrayList<>();
        final double[] sums=new double[10];
        int retained;
    }

    private static final class Spectrum {
        final String protein;
        final double pif;
        final double[] intensity=new double[10];
        final BigDecimal[] observed=new BigDecimal[10];
        final int[] candidates=new int[10];
        int rows;

        Spectrum(String protein,double pif) { this.protein=protein; this.pif=pif; }

        void accept(String raw,double signal) throws IOException {
            double mz=number(raw,"mz");
            if (mz<=0) throw new IOException("Expected positive centroid mz");
            rows++;
            if (signal==0) return;
            for (int i=0;i<10;i++) {
                if (Math.abs(mz-MASS[i])>.00301) continue;
                // Decimal comparison makes the published mass window reproducible at both edges.
                BigDecimal current=new BigDecimal(raw), centre=BigDecimal.valueOf(MASS[i]);
                BigDecimal delta=current.subtract(centre).abs();
                if (delta.compareTo(TOL)>=0) continue;
                candidates[i]++;
                int cmp=observed[i]==null?-1:delta.compareTo(observed[i].subtract(centre).abs());
                if (cmp<0 || cmp==0 && current.compareTo(observed[i])<0) {
                    observed[i]=current;
                    intensity[i]=signal;
                }
                return;
            }
        }
    }

    private static void tmt(Map<String,String> opts,Path peaks,Path proteins,Path dir,
                            Map<String,Object> m,List<String> warnings) throws IOException {
        Pin assignments=input(opts,"assignments"),lot=input(opts,"correction");
        double cutoff=fraction(FollowupSupport.required(opts,"min-pif"),"min-pif");
        String basis=FollowupSupport.required(opts,"basis");
        Correction correction=correction(lot.path(),basis,warnings);
        lot.check();
        var groups=new LinkedHashMap<String,Group>();
        try (var csv=open(proteins,ID,UNIQUE,FLAGS.get(0),FLAGS.get(1),FLAGS.get(2))) {
            for (var row:csv) {
                Group g=new Group();
                String id=field(row,ID);
                if (groups.put(id,g)!=null) throw new IOException("Duplicate protein group");
                String count=field(row,UNIQUE);
                if (!count.equals("0")) positive(count,UNIQUE);
                g.metadata.add(id);
                g.metadata.add(count);
                for (String key:FLAGS) {
                    String flag=row.get(key);
                    if (!flag.isBlank() && !flag.equals("+")) throw new IOException("Use blank or + for "+key);
                    g.metadata.add(flag);
                }
            }
        }
        var spectra=new LinkedHashMap<String,Spectrum>();
        try (var csv=open(assignments.path(),"spectrum","protein_id","pif")) {
            for (var row:csv) {
                String id=field(row,"protein_id"), key=field(row,"spectrum");
                if (!groups.containsKey(id)) throw new IOException("Missing protein metadata at assignment "+row.getRecordNumber());
                if (spectra.put(key,new Spectrum(id,fraction(field(row,"pif"),"pif")))!=null)
                    throw new IOException("Assign each spectrum exactly once within the plex");
            }
        }
        assignments.check();
        if (spectra.isEmpty()) throw new IOException("No spectrum assignments");
        long rows=0;
        try (var csv=open(peaks,"spectrum","mz","intensity")) {
            for (var row:csv) {
                Spectrum s=spectra.get(field(row,"spectrum"));
                if (s==null) throw new IOException("Unassigned spectrum at peak row "+row.getRecordNumber());
                s.accept(field(row,"mz"),nonnegative(field(row,"intensity"),"intensity"));
                rows++;
            }
        }
        if (rows==0) throw new IOException("No measured peak rows");
        int low=0,empty=0,used=0;
        long ambiguous=0;
        try (var qc=report(dir,"spectra","spectrum","protein_id","pif","peak_rows","reporters","status","relative_residual");
             var values=report(dir,"reporters","spectrum","channel","target_mz","observed_mz","candidates","raw","corrected")) {
            for (var entry:spectra.entrySet()) {
                String key=entry.getKey();
                Spectrum s=entry.getValue();
                int found=0;
                double scale=0;
                for (int j=0;j<10;j++) {
                    if (s.candidates[j]>1) ambiguous++;
                    if (s.candidates[j]>0) found++;
                    scale=Math.max(scale,s.intensity[j]);
                }
                String status;
                String residual="NA";
                double[] corrected=null;
                if (s.pif<cutoff) { status="below_pif"; low++; }
                else if (found==0) { status=s.rows==0?"no_peak_rows":"no_reporters"; empty++; }
                else {
                    status="included";
                    used++;
                    var target=new ArrayRealVector(s.intensity,true).mapDivideToSelf(scale);
                    var fit=PracmaNnls.fit(correction.matrix,target,correction.tolerance);
                    residual=Double.toString(Math.sqrt(fit.rss())/target.getNorm());
                    corrected=fit.coefficients();
                    Group g=groups.get(s.protein);
                    g.retained++;
                    for (int j=0;j<10;j++) {
                        corrected[j]*=scale;
                        if (corrected[j]<0) throw new IOException("Negative fit. Check lot conditioning");
                        g.sums[j]=add(g.sums[j],corrected[j]);
                    }
                }
                qc.printRecord(key,s.protein,s.pif,s.rows,found,status,residual);
                for (int j=0;j<10;j++)
                    values.printRecord(key,CHANNELS.get(j),MASS[j],s.observed[j]==null?"NA":s.observed[j].toPlainString(),
                            s.candidates[j],s.intensity[j],corrected==null?"NA":Double.toString(corrected[j]));
            }
        }
        writeTmt(dir,groups,correction.matrix);
        warnings.add("Check lot basis, PIF cutoff and residuals in spectra.tsv. Only included spectra enter protein sums.");
        if (ambiguous>0) warnings.add(ambiguous+" multiple-peak windows. Review nearest positive peaks in reporters.tsv.");
        if (low+empty>0) warnings.add(low+" below PIF and "+empty+" without usable reporters.");
        if (used==0) warnings.add("NO SPECTRA RETAINED. Verify assignments, PIF scale and reporter calibration.");
        m.put("assignments_sha256",assignments.sha256());
        m.put("correction_sha256",lot.sha256());
        m.put("percentage_basis",basis);
        m.put("min_pif",cutoff);
        m.put("tolerance_da",TOL.doubleValue());
        m.put("spectra",spectra.size());
        m.put("included",used);
        m.put("peak_rows",rows);
        m.put("multiple_peak_windows",ambiguous);
    }

    private static void writeTmt(Path dir,Map<String,Group> groups,RealMatrix matrix) throws IOException {
        var header=new ArrayList<>(List.of(ID,UNIQUE));
        header.addAll(FLAGS);
        try (var channels=report(dir,"channels","channel","target_mz","sample");
             var response=report(dir,"response");
             var result=report(dir,"protein-groups")) {
            response.print("observed");
            response.printRecord(CHANNELS);
            for (int j=0;j<10;j++) {
                String sample="Reporter intensity corrected "+j;
                header.add(sample);
                channels.printRecord(CHANNELS.get(j),MASS[j],sample);
                response.print(CHANNELS.get(j));
                for (int k=0;k<10;k++) response.print(matrix.getEntry(j,k));
                response.println();
            }
            result.printRecord(header);
            for (Group group:groups.values()) {
                for (String value:group.metadata) result.print(value);
                for (double value:group.sums) result.print(group.retained==0?"NA":Double.toString(value));
                result.println();
            }
        }
    }
}
