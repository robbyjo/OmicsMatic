/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete disk-backed allele ledgers for source eligibility and output reconciliation. */
final class GlimpseMarkers {
    private GlimpseMarkers() { }
    private static final byte[] MAGIC="OMICS-GLIMPSE-MARKERS1\n".getBytes(StandardCharsets.US_ASCII);
    record Marker(int position,String reference,String alternate,boolean sourceEligible) { }
    record Store(Path path,long records,Pin identity,int textLimit,long fileLimit) {
        Reader open(Runnable check)throws IOException {
            if(!pin(path,fileLimit,check).equals(identity))throw new IOException("Complete original marker ledger changed");return new Reader(this,check);
        }
    }
    static final class Writer implements AutoCloseable {
        final Path path;final DataOutputStream out;final GlimpseRequest.Limits limits;final Runnable check;
        long records,bytes;int previous;boolean finished;
        Writer(Path path,GlimpseRequest.Limits limits,Runnable check)throws IOException {
            this.path=path;this.limits=limits;this.check=check;out=new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path,StandardOpenOption.CREATE_NEW)));out.write(MAGIC);bytes=MAGIC.length;
        }
        private void text(String value)throws IOException {
            byte[] raw=value.getBytes(StandardCharsets.UTF_8);
            if(raw.length>4L*limits.lineCharacters()||bytes>limits.fileBytes()-4-raw.length)throw new IOException("Complete marker ledger string/file capacity exceeded");out.writeInt(raw.length);out.write(raw);bytes+=4L+raw.length;
        }
        void row(Marker marker)throws IOException {
            check.run();if(finished||marker.position<1||marker.position<previous||++records>limits.variants()||bytes>limits.fileBytes()-5)
                throw new IOException("Complete original marker ledger order/capacity differs");
            out.writeInt(marker.position);out.writeBoolean(marker.sourceEligible);bytes+=5;text(marker.reference);text(marker.alternate);previous=marker.position;
        }
        Store finish()throws IOException {
            check.run();if(finished||bytes>limits.fileBytes()-12)throw new IOException("Complete marker ledger exceeds capacity or is already finished");
            out.writeInt(0);out.writeLong(records);out.close();finished=true;
            return new Store(path,records,pin(path,limits.fileBytes(),check),limits.lineCharacters(),limits.fileBytes());
        }
        @Override public void close()throws IOException { out.close(); }
    }
    static final class Reader implements AutoCloseable {
        final Store store;final DataInputStream in;final Runnable check;long rows;int previous;boolean ended;
        Reader(Store store,Runnable check)throws IOException {
            this.store=store;this.check=check;in=new DataInputStream(new BufferedInputStream(Files.newInputStream(store.path)));
            if(!Arrays.equals(in.readNBytes(MAGIC.length),MAGIC)) { in.close();throw new IOException("Original marker ledger header differs"); }
        }
        private String text()throws IOException {
            int n=in.readInt();if(n<1||n>4L*store.textLimit||n>store.identity.bytes())throw new IOException("Invalid complete marker ledger string");
            byte[] bytes=in.readNBytes(n);if(bytes.length!=n)throw new EOFException("Truncated original marker ledger");return utf8(bytes);
        }
        Marker next()throws IOException {
            check.run();if(ended)return null;int position=in.readInt();
            if(position==0) {
                if(in.readLong()!=rows||rows!=store.records||in.read()!=-1||!pin(store.path,store.fileLimit,check).equals(store.identity))throw new IOException("Original marker ledger incomplete or changed");ended=true;return null;
            }
            if(position<1||position<previous||++rows>store.records)throw new IOException("Original marker ledger order/population differs");
            previous=position;boolean eligible=in.readBoolean();return new Marker(position,text(),text(),eligible);
        }
        void finish()throws IOException { if(!ended)throw new IOException("Complete original marker ledger EOF not reached; no prefix admitted"); }
        @Override public void close()throws IOException { in.close(); }
    }
}
