/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.concurrent.*;
import java.util.concurrent.atomic.AtomicBoolean;

/** Pull interface over the complete raw reader and independent whole CSI audit. */
final class GlimpseBcfStream implements AutoCloseable {
    private record End(ShapeitBcf.Report records,GlimpseCsi.Report index) { }
    private record Failed(Throwable cause) { }
    private final ArrayBlockingQueue<Object> queue=new ArrayBlockingQueue<>(1);
    private final AtomicBoolean closed=new AtomicBoolean();
    private final Runnable cancellation;
    private final Thread worker;
    private End end;
    private boolean headerRead;
    GlimpseBcfStream(Path bcf,Path csi,ShapeitBcf.Limits raw,GlimpseCsi.Limits index,Runnable cancellation) {
        this.cancellation=cancellation;
        Runnable check=()-> { if(closed.get()||Thread.currentThread().isInterrupted())throw new CancellationException("Owned GLIMPSE BCF reader cancelled");cancellation.run(); };
        worker=new Thread(()-> {
            try(var audit=GlimpseCsi.open(bcf,csi,index,check)) {
                var report=ShapeitBcf.read(bcf,raw,new ShapeitBcf.Visitor() {
                    @Override public void header(ShapeitBcf.HeaderView header)throws IOException { audit.header(header);put(header); }
                    @Override public void row(ShapeitBcf.Row row)throws IOException { audit.row(row);put(row); }
                },check);
                var checked=audit.finish();
                if(!report.complete()||!checked.complete()||report.records()!=checked.records())throw new IOException("Whole BCF/CSI populations differ");
                put(new End(report,checked));
            } catch(Throwable failure) {
                if(!closed.get())try { put(new Failed(failure)); } catch(IOException ignored) { /* consumer owns cancellation */ }
            }
        },"omicsmatic-glimpse-bcf-reader");
        worker.setDaemon(true);worker.start();
    }
    private void put(Object event)throws IOException {
        try { while(!closed.get())if(queue.offer(event,25,TimeUnit.MILLISECONDS))return; }
        catch(InterruptedException interrupted) { Thread.currentThread().interrupt();throw new IOException("Owned GLIMPSE BCF reader interrupted",interrupted); }
        throw new IOException("Owned GLIMPSE BCF reader closed");
    }
    private Object take()throws IOException {
        if(closed.get())throw new IOException("GLIMPSE BCF stream is closed");
        try {
            while(true) {
                cancellation.run();Object event=queue.poll(25,TimeUnit.MILLISECONDS);
                if(event instanceof Failed failed) {
                    if(failed.cause instanceof CancellationException cancelled)throw cancelled;
                    if(failed.cause instanceof Error error)throw error;
                    throw new IOException("Complete GLIMPSE BCF/CSI decoding failed; no prefix admitted",failed.cause);
                }
                if(event!=null)return event;
                if(!worker.isAlive()&&queue.isEmpty())throw new IOException("GLIMPSE BCF reader ended without complete EOF admission");
            }
        } catch(InterruptedException interrupted) { Thread.currentThread().interrupt();throw new IOException("GLIMPSE BCF consumer interrupted",interrupted); }
    }
    ShapeitBcf.HeaderView header()throws IOException {
        if(headerRead)throw new IOException("BCF header already consumed");headerRead=true;
        if(take() instanceof ShapeitBcf.HeaderView header)return header;
        throw new IOException("Whole GLIMPSE BCF header is missing");
    }
    ShapeitBcf.Row next()throws IOException {
        if(!headerRead)throw new IOException("Consume the complete BCF header first");
        if(end!=null)return null;
        Object event=take();if(event instanceof ShapeitBcf.Row row)return row;
        if(event instanceof End complete) { end=complete;return null; }
        throw new IOException("Unexpected complete BCF stream event");
    }
    ShapeitBcf.Report finish()throws IOException {
        if(end==null)throw new IOException("Whole BCF EOF not consumed; no record prefix admitted");return end.records;
    }
    @Override public void close()throws IOException {
        if(closed.compareAndSet(false,true)) {
            worker.interrupt();boolean interrupted=Thread.interrupted();
            long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(5);
            try {
                while(worker.isAlive()&&System.nanoTime()<deadline)
                    try { worker.join(25); } catch(InterruptedException signal) { interrupted=true; }
                if(worker.isAlive())throw new IOException("Owned GLIMPSE BCF reader did not stop; dependent result is not complete");
            } finally { queue.clear();if(interrupted)Thread.currentThread().interrupt(); }
        }
    }
}
