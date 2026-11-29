/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.genetics.MungeSumstatsMath.*;

/** Complete exported output statistics; no claim to independently redo all QC. */
final class MungeSumstatsAudit {
    private MungeSumstatsAudit() { }
    static double[] field(Path root,String name,Map<?,?> fields,int n,long cap,Runnable check)throws IOException {
        var spec=object(fields.get(name));keys(spec,"file","identity");String file=text(spec.get("file"));
        if(!file.equals(name+".f64"))throw new IOException("Unexpected original numeric field path");
        Pin wanted=fingerprint(spec.get("identity"),cap);Path path=root.resolve(file);
        if(wanted.bytes()!=8L*n||!pin(path,cap,check).equals(wanted))throw new IOException("Complete original numeric field differs: "+name);
        double[] out=new double[n];try(var in=Files.newInputStream(path)){
            byte[] block=new byte[65536];int offset=0;
            while(offset<n){check.run();int bytes=Math.min(block.length,(int)Math.min((long)(n-offset)*8,Integer.MAX_VALUE));if(in.readNBytes(block,0,bytes)!=bytes)throw new EOFException("Truncated original numeric output");var b=ByteBuffer.wrap(block,0,bytes).order(ByteOrder.LITTLE_ENDIAN);for(int j=0;j<bytes/8;j++){double value=b.getDouble();if(!Double.isFinite(value))throw new IOException("Nonfinite original "+name+"; no complete result or repair");out[offset++]=value;}}
            if(in.read()!=-1)throw new IOException("Trailing original numeric output");
        }
        return out;
    }
    static Map<String,Object> run(Path bundle,Map<?,?> request,Runnable check)throws IOException {
        Path root=bundle.resolve("source/native-output");var md=object(json(root.resolve("metadata.json"),4_194_304));keys(md,"rows","original_columns","fields","z_relationship_mode","storage");
        int n=(int)integer(md.get("rows"),1,integer(request.get("maximum_rows"),1,100_000_000));var fields=object(md.get("fields"));var columns=strings(md.get("original_columns"));
        Set<String> allowed=Set.of("BETA","OR","LOG_ODDS","SIGNED_SUMSTAT","SE","P","Z","N","Neff","Neff_ldsc","Neff_giant","Neff_metal","N_CAS","N_CON");
        if(!allowed.containsAll(fields.keySet())||!new HashSet<>(columns).containsAll(fields.keySet())||!"FINITE_FLOAT64_LE".equals(md.get("storage")))throw new IOException("Original numeric schema differs");
        long cap=integer(request.get("maximum_numeric_bytes"),8,2_000_000_000);if(Math.multiplyExact(8L*n,Math.max(1,fields.size()))>cap)throw new IOException("Complete native output exceeds declared numeric capacity; no row subset admitted");
        var data=new HashMap<String,double[]>();for(Object key:fields.keySet()){String name=text(key);data.put(name,field(root,name,fields,n,cap,check));}
        var options=object(request.get("format_arguments"));Object z=options.get("compute_z");String mode="NONE";
        if(Boolean.TRUE.equals(options.get("force_new_z"))&&z instanceof String s&&Set.of("P","BETA").contains(s.toUpperCase(Locale.ROOT))&&!Boolean.FALSE.equals(options.get("allele_flip_z")))mode=s.toUpperCase(Locale.ROOT);
        if(!mode.equals(md.get("z_relationship_mode")))throw new IOException("Original requested Z audit mode differs");
        double maximumError=0;long checks=0;
        if(!mode.equals("NONE")){
            if(!data.containsKey("BETA")||!data.containsKey("Z")||!data.containsKey(mode.equals("P")?"P":"SE"))throw new IOException("Original recomputed-Z output fields incomplete");
            double[] beta=data.get("BETA"),observed=data.get("Z"),other=data.get(mode.equals("P")?"P":"SE");
            for(int i=0;i<n;i++){check.run();double expected=mode.equals("P")?zFromP(beta[i],other[i]):zFromBeta(beta[i],other[i]);double error=Math.abs(expected-observed[i]);maximumError=Math.max(maximumError,error);if(error>2e-10*Math.abs(expected)+128*Math.ulp(expected))throw new IOException("Original signed-Z relationship differs at complete output row "+(i+1));checks++;}
        }
        return Map.ofEntries(Map.entry("status","PASS_COMPLETE_EXPORTED_MUNGESUMSTATS_NUMERIC_OUTPUT"),Map.entry("rows",n),Map.entry("numeric_fields",new TreeSet<>(data.keySet())),Map.entry("checked_finite_numeric_values",(long)n*data.size()),Map.entry("signed_z_relationship_mode",mode),Map.entry("signed_z_relationship_rows",checks),Map.entry("maximum_absolute_z_error",maximumError),Map.entry("independent_full_QC_or_reference_allele_reconstruction",false),Map.entry("independent_raw_RDS_decode",false),Map.entry("whole_paper_reproduced",false),Map.entry("whole_goal_complete",false));
    }
}
