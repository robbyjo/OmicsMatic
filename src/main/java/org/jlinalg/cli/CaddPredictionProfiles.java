/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.CaddLinearScoring;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original source/model/package identities; no original model parameters or executables are bundled. */
final class CaddPredictionProfiles {
    private CaddPredictionProfiles() { }
    static final String RESOURCE="/org/jlinalg/omics/cadd-prediction/";
    static final Pin PROFILE=new Pin(252926,"7e813b9ad77f2d82cb800ce912d8b680f803bc5f402aaf29e7008207375ef1c6");
    static final Pin IMAGES=new Pin(469,"5a1fcc3f8aaabe75ae295a839c50de2b66131b50745a0107e9235cfb5c820538");
    static byte[] resource(String name,Pin expected)throws IOException {
        try(var stream=CaddPredictionProfiles.class.getResourceAsStream(RESOURCE+name)) {
            if(stream==null)throw new NextflowProcess.Unavailable("Required packaged CADD prediction profile/helper is unavailable; use a complete current project JAR or skip dependent analysis");
            byte[] raw=stream.readNBytes(Math.toIntExact(expected.bytes()+1));
            if(!new Pin(raw.length,sha(raw)).equals(expected))throw new IOException("Changed packaged CADD prediction profile/helper: "+name);
            return raw;
        }
    }
    static Map<?,?> profile()throws IOException {
        var p=object(NextflowParameters.parse(utf8(resource("PROFILES.json",PROFILE)),2097152,100000));
        integer(p.get("schema_version"),1,1);
        if(!object(p.get("models")).keySet().equals(Set.of("GRCh37","GRCh38"))
                ||!"d0a49aeabba01b75d1f0d1061a2f20c1404d1337".equals(object(p.get("source")).get("commit"))
                ||!"PREDICT_ALL".equals(p.get("prediction_mode")))throw new IOException("Original CADD prediction source/model/mode census differs");
        return p;
    }
    static Map<?,?> assembly(String assembly)throws IOException {
        var all=object(profile().get("models"));
        if(!all.containsKey(assembly))throw new NextflowProcess.Unavailable("Exact CADD1.6 assembly is not represented: "+assembly+"; no different model or assembly is substituted");
        return object(all.get(assembly));
    }
    static Map<String,Pin> sourceFiles()throws IOException {
        var result=new TreeMap<String,Pin>();
        for(var row:object(object(profile().get("source")).get("files")).entrySet())result.put(member(text(row.getKey())),fingerprint(row.getValue(),1000000000L));
        if(result.size()!=47)throw new IOException("Complete original CADD source population differs");return result;
    }
    static Map<?,?> configuration(String assembly,boolean annotations)throws IOException {
        return object(object(assembly(assembly).get("configurations")).get(annotations?"annotations":"scores"));
    }
    static List<?> packages(String kind)throws IOException {
        var all=object(profile().get("runtime_packages"));
        if(!all.containsKey(kind))throw new IOException("Unknown CADD runtime role");
        var rows=list(all.get(kind));int expected=switch(kind){case "science"->316;case "engine"->91;case "manager"->90;default->throw new IOException("Unknown CADD runtime role");};
        if(rows.size()!=expected)throw new IOException("Complete CADD source runtime package population differs");return rows;
    }
    static CaddLinearScoring model(Path definition,String assembly)throws IOException {
        var p=object(json(definition,2097152));var spec=assembly(assembly);int n=(int)integer(spec.get("features"),1,10000);
        keys(p,"assembly","features","source_model_sha256","with_mean","with_std","copy","intercept","coefficients","scales","means","variances");
        if(!assembly.equals(p.get("assembly"))||integer(p.get("features"),1,10000)!=n
                ||!text(p.get("source_model_sha256")).equals(fingerprint(spec.get("model_pin"),1000000000L).sha256())
                ||!Boolean.FALSE.equals(p.get("with_mean"))||!Boolean.TRUE.equals(p.get("with_std"))||!Boolean.FALSE.equals(p.get("copy")))
            throw new IOException("Full original CADD assembly/model/scaler identity differs");
        var arrays=object(spec.get("arrays"));var values=new HashMap<String,double[]>();
        for(String key:List.of("coefficients","scales","means","variances"))values.put(key,array(list(p.get(key)),n,object(arrays.get(key)),key));
        double intercept=array(List.of(p.get("intercept")),1,object(spec.get("intercept")),"intercept")[0];
        return new CaddLinearScoring(values.get("coefficients"),values.get("scales"),intercept);
    }
    private static double[] array(List<?> values,int n,Map<?,?> expected,String name)throws IOException {
        if(values.size()!=n||integer(expected.get("elements"),1,10000)!=n)throw new IOException("Incomplete original CADD model array: "+name);
        double[] result=new double[n];var bytes=ByteBuffer.allocate(Math.multiplyExact(n,8)).order(ByteOrder.LITTLE_ENDIAN);
        for(int i=0;i<n;i++) {
            try{result[i]=Double.parseDouble(text(values.get(i)));}catch(NumberFormatException invalid){throw new IOException("Invalid original CADD model parameter: "+name,invalid);}
            if(!Double.isFinite(result[i]))throw new IOException("Nonfinite original CADD model parameter: "+name);
            bytes.putDouble(result[i]);
        }
        if(!new Pin(bytes.capacity(),sha(bytes.array())).equals(fingerprint(expected,1000000000L)))throw new IOException("Original full CADD model array bytes differ: "+name);
        return result;
    }
}
