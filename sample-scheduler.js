/**
 * Keeps the GPU busy by maintaining a short queue of work. This is independent of animation frames, which only have to
 * add the command to draw the current image to the same queue.
 *
 * Commands can't be interrupted, so the image has to wait for everything that is already in the queue. A long queue
 * delays the image, but a short one runs empty if the timer or the browser is late.
 *
 * Finished work is only noticed with a delay, because fences are only checked by a timer (see timerDelay) and some
 * browsers report them late (after about 8 ms in Firefox, even if there was nothing to do). This is measured in the
 * beginning, otherwise it would be mistaken for a slow GPU. The amount of work that is not known to be finished has to
 * be sufficient for this delay and the intended queue:
 *
 *     maxPendingPixels = pixelsPerMs * (fenceDelay + queueTime)
 *
 * This is self-correcting: If there is not enough work to keep the GPU busy, all of it is finished within fenceDelay.
 * The measured speed is too low in this case, but maxPendingPixels still increases by a factor of up to
 * 1 + queueTime / fenceDelay.
 *
 * Pixels are counted once for every sample.
 */
class SampleScheduler {

    /**
     * @param {!WebGL2RenderingContext} gl The WebGL2 context.
     * @param {!PathTracer} pathTracer The path tracer.
     * @param {number} targetSamples Stop when this number of samples is reached.
     */
    constructor(gl, pathTracer, targetSamples) {
        this.gl = gl;
        this.pathTracer = pathTracer;
        this.targetSamples = targetSamples;

        this.runInBackground = false; // Continue while the page is hidden

        this.timerDelay = 4; // Time in ms between two checks for finished work
        this.queueTime = 8; // Intended GPU time for the work in the queue in ms
        this.batchTime = 2; // Intended GPU time for a single batch in ms
        this.maxDrawCalls = 64; // Per refill, limits the CPU time for very small resolutions
        this.measurementTime = 20; // Minimum time in ms to measure the speed of the GPU
        this.delayMeasurements = 15; // Number of measurements for the delay of fences, the median is used

        this.finishedSamples = 0; // Total amount of work done, includes fractions of samples

        this.running = false;
        this.timer = new WorkerTimer(() => this.pump(), this.timerDelay);
        this.reset();

        document.addEventListener("visibilitychange", () => {
            this.interrupted = true;
            this.pump();
        });
    }

    /**
     * Forget all submitted batches and measurements. This is required when the context was lost.
     */
    reset() {
        this.inFlight = [];
        this.interrupted = false;
        this.fenceDelays = [];
        this.fenceDelay = undefined; // In ms, not known yet
        this.batchPixels = 1024;
        this.maxPendingPixels = 1024; // Start small and increase the size as soon as the speed is known.
        this.startMeasurement();
    }

    start() {
        this.running = true;
        this.wake();
    }

    stop() {
        this.running = false;
        this.interrupted = true;
        this.timer.cancel();
    }

    /**
     * Continue if there is new work to do. This has to be called after the camera or the resolution was changed.
     */
    wake() {
        if (!this.timer.isActive) this.pump();
    }

    /**
     * Remove finished batches from the queue and fill it up. This is repeated until there is nothing left to do.
     */
    pump() {
        this.timer.cancel();
        if (!this.running || (document.hidden && !this.runInBackground) || this.gl.isContextLost()) return;

        this.collect();
        if (this.hasWork()) {
            if (this.fenceDelay === undefined) {
                if (this.inFlight.length === 0) this.addFence(0);
            } else {
                const pendingPixels = this.inFlight.reduce((sum, batch) => sum + batch.pixels, 0);
                this.refill(this.maxPendingPixels - pendingPixels);
            }
        }

        if (this.inFlight.length > 0) this.timer.start();
    }

    hasWork() {
        return this.pathTracer.isReady && this.pathTracer.nextSample < this.targetSamples;
    }

    /**
     * Submit work in small batches. It is only noticed that a batch is finished when all of it is done, so the GPU would
     * run out of work before the next refill if everything was submitted as a single batch.
     *
     * @param {number} maxPixels The approximate number of pixels to render.
     */
    refill(maxPixels) {
        let batchPixels = 0;
        for (let i = 0; i < this.maxDrawCalls && maxPixels >= this.batchPixels && this.hasWork(); ++i) {
            const maxSamples = this.targetSamples - this.pathTracer.nextSample;
            batchPixels += this.pathTracer.samplePart(this.batchPixels - batchPixels, maxSamples);
            if (batchPixels >= this.batchPixels) {
                this.addFence(batchPixels);
                maxPixels -= batchPixels;
                batchPixels = 0;
            }
        }
        if (batchPixels > 0) this.addFence(batchPixels);
    }

    /**
     * @param {number} pixels The number of pixels that were submitted since the last fence.
     */
    addFence(pixels) {
        const samples = pixels / this.pathTracer.pixelsPerSample;

        const sync = this.gl.fenceSync(this.gl.SYNC_GPU_COMMANDS_COMPLETE, 0);
        this.gl.flush(); // Otherwise, the fence might never be signaled.
        this.inFlight.push({sync, pixels, samples, submitted: performance.now()});
    }

    collect() {
        const wasIdle = this.inFlight.length === 0;

        while (this.inFlight.length > 0 && this.isSignaled(this.inFlight[0].sync)) {
            const batch = this.inFlight.shift();
            this.gl.deleteSync(batch.sync);
            this.finishedSamples += batch.samples;
            this.measurement.pixels += batch.pixels;
            if (batch.pixels === 0 && !this.interrupted) this.updateFenceDelay(performance.now() - batch.submitted);
        }

        if (wasIdle || this.interrupted) {
            // There is an unknown amount of time without any work, so the measurement is useless.
            this.interrupted = false;
            this.startMeasurement();
        } else {
            this.updateQueueSize();
        }
    }

    isSignaled(sync) {
        return this.gl.getSyncParameter(sync, this.gl.SYNC_STATUS) === this.gl.SIGNALED;
    }

    updateFenceDelay(delay) {
        this.fenceDelays.push(delay);
        if (this.fenceDelays.length < this.delayMeasurements) return;

        this.fenceDelays.sort((a, b) => a - b);
        this.fenceDelay = this.fenceDelays[this.fenceDelays.length >> 1];
        this.startMeasurement();
    }

    startMeasurement() {
        this.measurement = {start: performance.now(), pixels: 0};
    }

    /**
     * Adapt the amount of work to the speed of the GPU.
     */
    updateQueueSize() {
        const {start, pixels} = this.measurement;
        const elapsed = performance.now() - start;
        if (elapsed < this.measurementTime || pixels === 0) return;

        const pixelsPerMs = pixels / elapsed;
        this.batchPixels = pixelsPerMs * this.batchTime;
        this.maxPendingPixels = pixelsPerMs * (this.fenceDelay + this.queueTime);
        this.startMeasurement();
    }

}
