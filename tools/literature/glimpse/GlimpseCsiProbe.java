/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Path;
import java.util.Map;
import static org.jlinalg.cli.NextflowFiles.*;

/** Independent whole-record CSI association driver for original BCF fixtures. */
public final class GlimpseCsiProbe {
    private GlimpseCsiProbe() { }
    public static void main(String[] args)throws Exception {
        if(args.length!=3)throw new IllegalArgumentException("Require complete BCF, CSI and NEW diagnostic JSON");
        Path bcf=Path.of(args[0]),csi=Path.of(args[1]),out=Path.of(args[2]);
        var raw=new ShapeitBcf.Limits(1000000,10000000,100000000000L,8589934592L,68719476736L,
                1073741824,100000,33554432,16777216,32767,255,64,100000000);
        var limits=new GlimpseCsi.Limits(8589934592L,68719476736L,1073741824,100000,1000000,4000000,10000000,33554432,67108864);
        try(var index=GlimpseCsi.open(bcf,csi,limits,()->{})) {
            var decoded=ShapeitBcf.read(bcf,raw,new ShapeitBcf.Visitor() {
                @Override public void header(ShapeitBcf.HeaderView header)throws java.io.IOException { index.header(header); }
                @Override public void row(ShapeitBcf.Row row)throws java.io.IOException { index.row(row); }
            },()->{});
            var audit=index.finish();
            if(!decoded.complete()||!audit.complete()||decoded.records()!=audit.records())throw new java.io.IOException("Whole BCF/CSI populations differ");
            writeJson(out,Map.of("status","PASS_COMPLETE_ORIGINAL_BCF_CSI_ASSOCIATION","records",audit.records(),
                    "references",audit.references(),"bins",audit.bins(),"chunks",audit.chunks(),
                    "bcf_sha256",audit.bcfSha256(),"csi_sha256",audit.csiSha256(),
                    "imputation_adapter_qualified",false,"catalog_credit",0));
            System.out.println("PASS_COMPLETE_ORIGINAL_BCF_CSI_ASSOCIATION records="+audit.records());
        }
    }
}
