/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.Pin;

/** Yeo and Burge's maximum entropy splice-site scores, with external 2004 tables. */
final class MaxEntScanModel {
    // Each four-element vector uses A,C,G,T order. Coordinates are transcript-oriented.
    private static final double[] BG={.27,.23,.23,.27};
    private static final double[][] FIRST={{.004,.0032,.9896,.0032},{.9903,.0032,.0034,.0030}};
    private static final double[][] SECOND={{.0034,.0039,.0042,.9884},{.0027,.0037,.9905,.0030}};
    // The acceptor decomposes into five 7-mers divided by four shared margins.
    private static final int[] OFFSETS={0,7,14,4,11,4,7,11,14};
    private static final int[] LENGTHS={7,7,7,7,7,3,4,3,4};
    private static final String[] HASHES={
        "7a962ae8281326b8ce23a7de5ae68f8bc2f7872c415e66917c97081b70688600",
        "f0393d2f79a85aa5c65af6c1f1cb3e3437f858f744cf27f605eb061b02ed84a6",
        "7e5fe11a137d906c11f599bf72268f3e0d174cbf666dee0c56729e832564468a",
        "44ca939b63385490331e63b254da04d39b354643ea408f4c4206012a3ec2c4be",
        "f699b1cf27f4095fb9dc7a1b09dcd070f90fd6bc2c4f854882f44a8344b9a336",
        "86dae8a98baf951771556b4fe484803fd067fb4b19b8bf6a712aa028bccd3f89",
        "117dca2576362ae5c7bc4dacc453c547088fea5c39504bd0be2c8999d33ef171",
        "3dbf2162ff17b6432009308c7f35b25848df4300ebc15448d86724a91da25878",
        "e9a7d710d3682227aeab1229f5c26f0c24fd4efe3ea9a0749c6b7d54578ed561",
        "912cf2630a359909305e7b94e48d2f878694d1bd21a34cc2136e3c56cae484ca",
        "905d50cc4c1f6c22659cc96b4a95952a45846242b2a3d8b0dd2767254cbc7e1b"
    };
    private final double[] donors;
    private final double[][] acceptors;

    MaxEntScanModel(double[] donors,double[][] acceptors) {
        this.donors=donors;
        this.acceptors=acceptors;
    }

    static MaxEntScanModel load(Path dir,Map<String,Object> manifest) throws IOException {
        var inputs=new LinkedHashMap<String,String>();
        manifest.put("model_sha256",inputs);
        var tables=new double[9][];
        double[] donor=new double[1<<14];
        for (int i=0;i<HASHES.length;i++) {
            String name=switch (i) {
                case 0 -> "me2x5";
                case 1 -> "splicemodels/splice5sequences";
                default -> "splicemodels/me2x3acc"+(i-1);
            };
            Path file=dir.resolve(name);
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable(
                    "Missing "+name+". Supply the unpacked MaxEntScan directory with --models. See docs/literature/maxentscan.md");
            var pin=Pin.read(file);
            if (!HASHES[i].equals(pin.sha256())) throw new IOException(
                    "Unexpected "+name+" digest. Restore the original 2004 model files without conversion");
            inputs.put(name,pin.sha256());
            double[] target=i<2 ? donor : new double[1<<(2*LENGTHS[i-2])];
            try (var r=Files.newBufferedReader(file)) {
                for (int n=0;n<target.length;n++) {
                    String s=r.readLine();
                    if (s==null) throw new IOException("Incomplete model "+name);
                    if (i==1) {
                        if (s.length()!=7 || index(s,0,7)!=n) throw new IOException("Unexpected donor key order");
                    } else {
                        double v=Double.parseDouble(s.trim());
                        if (!(v>0) || !Double.isFinite(v)) throw new IOException("Invalid weight in "+name);
                        target[n]=v;
                    }
                }
                if (r.readLine()!=null) throw new IOException("Unexpected trailing data in "+name);
            }
            pin.check();
            if (i>=2) tables[i-2]=target;
        }
        return new MaxEntScanModel(donor,tables);
    }

    private static int base(char c) {
        int b="ACGT".indexOf(c);
        if (b<0) throw new IllegalArgumentException("Ambiguous splice-site base. Check the supplied human reference");
        return b;
    }

    private static int index(String seq,int offset,int length) {
        int key=0;
        for (int i=offset;i<offset+length;i++) key=4*key+base(seq.charAt(i));
        return key;
    }

    double score(String seq,boolean donor) {
        if (seq.length()!=(donor ? 9 : 23)) throw new IllegalArgumentException("Incorrect splice-site length");
        int site=donor?0:1, k=donor?3:18;
        int b1=base(seq.charAt(k)), b2=base(seq.charAt(k+1));
        double consensus=(FIRST[site][b1]*SECOND[site][b2])/(BG[b1]*BG[b2]);
        String rest=seq.substring(0,k)+seq.substring(k+2);
        double context;
        if (donor) context=donors[index(rest,0,7)];
        else {
            double numerator=1,denominator=1;
            for (int i=0;i<LENGTHS.length;i++) {
                double weight=acceptors[i][index(rest,OFFSETS[i],LENGTHS[i])];
                if (i<5) numerator*=weight;
                else denominator*=weight;
            }
            context=numerator/denominator;
        }
        return Math.log(consensus*context)/Math.log(2);
    }
}
