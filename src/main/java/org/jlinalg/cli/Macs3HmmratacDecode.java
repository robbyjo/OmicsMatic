/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.cli.Macs3HmmratacPeaks.Segment;

/** Decode MACS3's saved bin table in the independently specified sequences. */
final class Macs3HmmratacDecode {
    private Macs3HmmratacDecode() {}

    static final String HELP = """
        macs3 hmmratac-decode --model MODEL.json --bins NAME_training_data.txt
          --lengths NAME_training_lengths.txt --out NEW [--fold-change SIGNAL.bdg --minlen N]
          Use the original four extracted fragment signals and one sequence length per line.
          The six bin columns are chromosome, end, short, mono, di and tri. No header.
          Writes posteriors.tsv and states.bed. A fold-change bedGraph enables accessible_regions.narrowPeak.
          Use the original hmmratac command for training and whole-library fragment processing.
        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || (args.length==1 && Set.of("help","-h","--help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("model","bins","lengths","fold-change","minlen","out"));
            return VariantScoreAnalysis.execute("macs3","hmmratac-decode",opts,out,err,
                    (dir,manifest,warnings)->execute(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See macs3 hmmratac-decode --help.");
            return 2;
        }
    }

    private static Path input(Map<String,String> opts,String name) throws Exception {
        Path file=Path.of(FollowupSupport.required(opts,name)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Restore the "+name+" input at "+file);
        return file;
    }

    private static String chromosome(String text) throws IOException {
        // MACS3's Python training-data export formats a bytes object with its repr.
        if (text.length()>2 && text.charAt(0)=='b' && (text.charAt(1)==39 || text.charAt(1)==34)
                && text.charAt(text.length()-1)==text.charAt(1)) {
            var name=new StringBuilder();
            for (int i=2;i<text.length()-1;i++) {
                char c=text.charAt(i);
                if (c==92) {
                    if (++i>=text.length()-1) throw new IOException("Incomplete chromosome escape");
                    c=text.charAt(i);
                    if (c=='x') {
                        if (i+2>=text.length()-1) throw new IOException("Incomplete chromosome hex escape");
                        c=(char)Integer.parseInt(text.substring(i+1,i+3),16);
                        i+=2;
                    } else if (c!=92 && c!=34 && c!=39) throw new IOException("Unsupported escape in chromosome");
                }
                name.append(c);
            }
            text=name.toString();
        }
        if (text.isEmpty() || text.chars().anyMatch(c->c<=32 || c==127)) throw new IOException("Invalid chromosome in the bin table");
        return text;
    }

    private static final class States {
        final List<Segment> segments=new ArrayList<>();
        final Set<String> completed=new HashSet<>();
        String chrom;
        int end;

        void bin(String name,int start,int stop,String label) throws IOException {
            boolean first=!name.equals(chrom);
            if (first) {
                if (completed.contains(name)) throw new IOException("Chromosome appears out of order: "+name);
                if (chrom!=null) completed.add(chrom);
                chrom=name;
                end=0;
            }
            if (start<end) throw new IOException("Bins overlap or are out of order on "+name+" at "+stop);
            if (start>end) segments.add(new Segment(name,end,start,"bg"));
            if (!first && !segments.isEmpty()) {
                Segment last=segments.get(segments.size()-1);
                if (last.chrom().equals(chrom) && last.end()==start && last.state().equals(label)) {
                    segments.set(segments.size()-1,new Segment(name,last.start(),stop,label));
                    end=stop;
                    return;
                }
            }
            segments.add(new Segment(name,start,stop,label));
            end=stop;
        }
    }

    static int millionths(double value) { return (int)Math.rint(value*1_000_000); }

    private static String decimal(int millionths) {
        if (millionths==1_000_000) return "1.000000";
        return "0."+Integer.toString(1_000_000+millionths).substring(1);
    }

    private static void execute(Map<String,String> options,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var inputs=new java.util.LinkedHashMap<String,Path>();
        for (String key:List.of("model","bins","lengths")) inputs.put(key,input(options,key));
        boolean peaks=options.containsKey("fold-change");
        if (!peaks && options.containsKey("minlen")) throw new IllegalArgumentException("Supply --fold-change when setting --minlen");
        if (peaks) inputs.put("fold-change",input(options,"fold-change"));
        int minLength=FollowupSupport.integer(options,"minlen",100,0,Integer.MAX_VALUE);
        var hashes=new java.util.LinkedHashMap<String,String>();
        for (var entry:inputs.entrySet()) hashes.put(entry.getKey(),FollowupSupport.hash(entry.getValue()));
        Macs3HmmModel model=Macs3HmmModel.read(inputs.get("model"));
        States states=new States();
        long rows=0;
        int sequences=0;
        try (BufferedReader bins=Files.newBufferedReader(inputs.get("bins")); BufferedReader lengths=Files.newBufferedReader(inputs.get("lengths"));
             BufferedWriter result=Files.newBufferedWriter(dir.resolve("posteriors.tsv"))) {
            result.write("chrom\tstart\tend\topen\tnuc\tbg\n");
            String length;
            while ((length=lengths.readLine())!=null) {
                int n=Integer.parseInt(length.trim());
                if (n<1 || n>Integer.MAX_VALUE/3) throw new IOException("Invalid region length at line "+(sequences+1));
                int[] ends=new int[n];
                double[] emission=new double[n*3], signal=new double[4];
                String chrom=null;
                for (int i=0;i<n;i++) {
                    String line=bins.readLine();
                    if (line==null) throw new IOException("Bin table ended before the declared sequence lengths");
                    String[] fields=line.split("\t",-1);
                    if (fields.length!=6) throw new IOException("Expected chromosome, end and four signals at row "+(rows+i+1));
                    String current=chromosome(fields[0]);
                    if (chrom==null) chrom=current;
                    if (!chrom.equals(current)) throw new IOException("A sequence length crosses chromosomes at bin "+(rows+i+1));
                    ends[i]=Integer.parseInt(fields[1]);
                    if (ends[i]<model.binsize) throw new IOException("Bin end precedes the model bin width at row "+(rows+i+1));
                    for (int j=0;j<4;j++) signal[j]=Double.parseDouble(fields[j+2]);
                    model.emission(signal,emission,3*i);
                }
                model.posterior(emission);
                for (int i=0;i<n;i++) {
                    int open=millionths(emission[3*i+model.open]), nuc=millionths(emission[3*i+model.nuc]);
                    int bg=millionths(emission[3*i+model.bg]), start=ends[i]-model.binsize;
                    String label=open>=nuc && open>=bg ? "open" : nuc>=bg ? "nuc" : "bg";
                    states.bin(chrom,start,ends[i],label);
                    result.write(chrom+"\t"+start+"\t"+ends[i]+"\t"+decimal(open)+"\t"+decimal(nuc)+"\t"+decimal(bg)+"\n");
                }
                rows+=n;
                sequences++;
            }
            if (rows==0 || bins.readLine()!=null) throw new IOException("Expected nonempty bins exactly covered by the sequence lengths");
        }
        try (var writer=Files.newBufferedWriter(dir.resolve("states.bed"))) {
            for (var s:states.segments) if (!s.state().equals("bg"))
                writer.write(s.chrom()+"\t"+s.start()+"\t"+s.end()+"\t"+s.state()+"\n");
        }
        if (peaks) {
            int count=Macs3HmmratacPeaks.write(states.segments,inputs.get("fold-change"),minLength,dir.resolve("accessible_regions.narrowPeak"));
            manifest.put("accessible_peak_count",count);
            if (count==0) warnings.add("No accessible peaks remained after MACS3 3.0.3 triplet selection and refinement. Inspect the states, fold-change track and minimum span.");
        }
        for (var entry:inputs.entrySet())
            if (!FollowupSupport.hash(entry.getValue()).equals(hashes.get(entry.getKey())))
                throw new IOException("Input changed during decoding: "+entry.getKey());
        manifest.put("input_sha256",hashes);
        manifest.put("model_family",model.family);
        manifest.put("model_binsize",model.binsize);
        manifest.put("independent_sequences",sequences);
        manifest.put("decoded_bins",rows);
    }
}
