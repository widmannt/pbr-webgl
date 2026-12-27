"use strict";

main();

function main() {

    let targetSamples;
    let resolution;

    const paramHandlers = {
        s: (values) => {
            if (values.length > 1) {
                console.warn("Multiple instances of 'samples' parameter, using the first value assigned.");
            }
            targetSamples = Number(values[0] || NaN);
            if (!Number.isInteger(targetSamples) || targetSamples < 0) {
                if (values[0]) console.warn("Invalid samples value: " + values[0]);
                targetSamples = Infinity;
            }
        },

        r: (values) => {
            if (values.length > 1) {
                console.warn("Multiple instances of 'resolution' parameter, using the first value assigned.");
            }
            if (values[0]) {
                const match = values[0].match(/^([1-9]\d*)x([1-9]\d*)$/);
                if (match) {
                    resolution = [+match[1], +match[2]];
                } else {
                    console.warn("Invalid resolution value: " + values[0]);
                }
            }
        }
    };

    const urlParams = new URLSearchParams(window.location.search);
    const urlParamKeys = new Set(urlParams.keys());

    Object.keys(paramHandlers).forEach(key => {
        paramHandlers[key](urlParams.getAll(key));
        urlParamKeys.delete(key);
    });
    urlParamKeys.forEach(key => console.warn("Unknown parameter: " + key));

    document.addEventListener("DOMContentLoaded", () => {
        try {
            renderer();
        } catch (error) {
            showMessage(error.message);
            throw error;
        }
    });



    function renderer() {
        const {canvas, gl} = initGl();
        const pathTracer = new PathTracer(gl);

        const scheduler = new SampleScheduler(gl, pathTracer, targetSamples);

        let currentResolution;
        observeResolution(canvas, resolution, newResolution => {
            currentResolution = newResolution;
            if (scheduler.running) applyResolution(); // This discards the current image, so it has to wait while paused.
        });

        function applyResolution() {
            if (currentResolution === undefined || gl.isContextLost()) return;
            if (pathTracer.updateResolution(currentResolution)) {
                console.debug("buffer resolution: %dx%d", ...pathTracer.bufferResolution);
            }
            scheduler.wake();
        }

        let displayedImage = null;
        let displayTime = 0;
        function nextFrame(timestamp) {
            requestAnimationFrame(nextFrame);

            const image = pathTracer.image;
            if (image !== null && image !== displayedImage
                && timestamp - displayTime >= displayInterval(timestamp - image.startTime)) {
                pathTracer.render();
                displayedImage = image;
                displayTime = timestamp;
                updateSampleCounter(displayedImage.samples);
            }

            updateSampleRate(timestamp, scheduler.finishedSamples);
        }

        applyResolution();
        scheduler.start();
        requestAnimationFrame(nextFrame);

        canvas.addEventListener("webglcontextlost", event => {
            event.preventDefault(); // Otherwise, the context will not be restored.
            scheduler.reset();
            showMessage("The WebGL context was lost. Waiting for the browser to restore it.");
        });

        canvas.addEventListener("webglcontextrestored", () => {
            enableExtensions(gl);
            pathTracer.initResources();
            updateSampleCounter(0);
            hideMessage();
            if (scheduler.running) applyResolution();
        });

        document.getElementById("exportButton").addEventListener("click", () => {
            pathTracer.render();
            exportImage(canvas, "image.png");
        });

        const rendererButton = document.getElementById("rendererButton");
        rendererButton.addEventListener("click", () => {
            if (scheduler.running) {
                scheduler.stop();
            } else {
                applyResolution();
                scheduler.start();
            }
            rendererButton.firstChild.data = scheduler.running ? "Pause" : "Resume";
        });

        initMouseListener(canvas, pathTracer, () => scheduler.wake());
        initSettings(pathTracer, () => scheduler.wake());

        const runInBackground = document.getElementById("runInBackground");
        runInBackground.checked = scheduler.runInBackground;
        runInBackground.addEventListener("change", () => {
            scheduler.runInBackground = runInBackground.checked;
        });
    }



    /**
     * Drawing the image takes GPU time that is better spent on more samples. The longer an image is rendered, the less it
     * changes, so it's sufficient to update it less often. While the camera is moving, every new image is displayed.
     *
     * @param {number} elapsed The time in ms since the first sample of the image was started.
     *
     * @return {number} The minimum time in ms between two updates of the canvas.
     */
    function displayInterval(elapsed) {
        return Math.min(1000, PathTracer.RELATIVE_UPDATE_INTERVAL * elapsed);
    }

    function initGl() {
        const canvas = document.getElementById("glCanvas");
        const gl = canvas.getContext("webgl2", {alpha: false, depth: false, antialias: false});

        if (gl === null) {
            throw Error("Unable to initialize WebGL2. Your browser or machine may not support it.");
        }

        enableExtensions(gl);

        const glUtils = WebGL2Utils.from(gl);

        return {canvas, gl, glUtils};
    }

    function enableExtensions(gl) {
        WebGL2Utils.from(gl).requireExtensions("EXT_color_buffer_float", "EXT_float_blend");
    }

    /**
     * Determine the resolution of the drawing buffer and report changes.
     *
     * @param {!HTMLCanvasElement} canvas The canvas.
     * @param {[number, number]} [fixedResolution] Use this resolution and adapt the size of the canvas to it. Otherwise,
     *     the resolution is determined by the size of the canvas.
     * @param {function([number, number])} callback Called with the resolution in device pixels.
     */
    function observeResolution(canvas, fixedResolution, callback) {
        if (fixedResolution !== undefined) {
            (function updateCssSize() {
                matchMedia(`(resolution: ${window.devicePixelRatio}dppx)`)
                    .addEventListener("change", updateCssSize, {once: true});
                canvas.style.width = fixedResolution[0] / window.devicePixelRatio + "px";
                canvas.style.height = fixedResolution[1] / window.devicePixelRatio + "px";
            })();
            callback(fixedResolution);
            return;
        }

        if (!("ResizeObserverEntry" in window && "devicePixelContentBoxSize" in ResizeObserverEntry.prototype)) {
            throw Error("Your browser is not supported: ResizeObserver with device-pixel-content-box is required.");
        }

        new ResizeObserver(entries => {
            const {inlineSize, blockSize} = entries[entries.length - 1].devicePixelContentBoxSize[0];
            if (inlineSize > 0 && blockSize > 0) callback([inlineSize, blockSize]);
        }).observe(canvas, {box: "device-pixel-content-box"});
    }

    function showMessage(message) {
        const element = document.getElementById("message");
        element.textContent = message;
        element.hidden = false;
    }

    function hideMessage() {
        document.getElementById("message").hidden = true;
    }

    function initMouseListener(canvas, pathTracer, onCameraChanged) {
        const helper = new MouseDragHelper(document, canvas);

        const leftDragListener = {
            onStartDragging(location) {
                this.lastMouseLocation = normalizeCoordinates(canvas, location);
            },
            onDrag(location) {
                const newMouseLocation = normalizeCoordinates(canvas, location);
                pathTracer.camera.theta += newMouseLocation[1] - this.lastMouseLocation[1];
                pathTracer.camera.phi -= newMouseLocation[0] - this.lastMouseLocation[0];
                pathTracer.updateCamera();
                onCameraChanged();

                this.lastMouseLocation = newMouseLocation;
            },
            onStopDragging() {
                printCameraInfo(pathTracer)
            }
        };

        const middleDragListener = {
            buttons: 4,
            onStartDragging(location) {
                this.lastMouseLocation = normalizeCoordinates(canvas, location);
            },
            onDrag(location) {
                const newMouseLocation = normalizeCoordinates(canvas, location);
                pathTracer.camera.distance -= 10 * (newMouseLocation[1] - this.lastMouseLocation[1]);
                pathTracer.updateCamera();
                onCameraChanged();

                this.lastMouseLocation = newMouseLocation;
            },
            onStopDragging() {
                printCameraInfo(pathTracer)
            }
        };

        helper.addMouseDragListener(leftDragListener);
        helper.addMouseDragListener(middleDragListener);
    }

    /**
     * Connect the controls with the settings of the path tracer. They have the same names.
     */
    function initSettings(pathTracer, onSettingsChanged) {
        function updateSetting(name, value) {
            pathTracer.updateSettings({[name]: value});
            onSettingsChanged();
        }

        const formats = {
            maxBounces: value => formatNumber(value, 0),
            lightPathsPerPixel: value => formatNumber(value, 2),
            lightVertexCacheSize: value => formatNumber(value, 0),
            heuristicExponent: value => formatNumber(value, 1) + ({1: " (balance)", 2: " (power)"}[value] || "")
        };

        const powersOfTwo = ["lightVertexCacheSize"]; // These sliders select the exponent.

        for (const [name, format] of Object.entries(formats)) {
            const slider = document.getElementById(name);
            const output = document.getElementById(name + "Value");

            const isPowerOfTwo = powersOfTwo.includes(name);
            const getValue = () => isPowerOfTwo ? 2 ** slider.valueAsNumber : slider.valueAsNumber;

            const setting = pathTracer.settings[name];
            slider.value = isPowerOfTwo ? Math.log2(setting) : setting;
            output.value = format(getValue());

            slider.addEventListener("input", () => {
                output.value = format(getValue());
                updateSetting(name, getValue());
            });
        }

        const russianRoulette = document.getElementById("russianRoulette");
        const nextEventEstimation = document.getElementById("nextEventEstimation");
        const lightTracing = document.getElementById("lightTracing");
        const pathConnections = document.getElementById("pathConnections");
        const sequence = document.getElementById("sequence");
        const scrambling = document.getElementById("scrambling");

        // Disable all controls that would have no effect.
        function updateState() {
            document.getElementById("lightPathsPerPixel").disabled = !lightTracing.checked;
            document.getElementById("lightVertexCacheSize").disabled = !pathConnections.checked;
            document.getElementById("heuristicExponent").disabled = !lightTracing.checked && !pathConnections.checked;
            scrambling.disabled = sequence.value === "independent";
        }

        for (const checkbox of [russianRoulette, nextEventEstimation, lightTracing, pathConnections]) {
            checkbox.checked = pathTracer.settings[checkbox.id];
            checkbox.addEventListener("change", () => {
                updateState();
                updateSetting(checkbox.id, checkbox.checked);
            });
        }

        for (const select of [sequence, scrambling]) {
            select.value = pathTracer.settings[select.id];
            select.addEventListener("change", () => {
                updateState();
                updateSetting(select.id, select.value);
            });
        }

        updateState();
    }

    const toolbar = document.getElementById("toolbar");
    function exportImage(canvas, fileName) {
        canvas.toBlob((blob) => {
            const a = document.createElement("a");
            a.appendChild(document.createTextNode(fileName));
            a.target = "_blank";
            a.rel = "noopener noreferrer";
            a.href = URL.createObjectURL(blob);
            a.download = fileName;
            toolbar.appendChild(a);
        });
    }

    function printCameraInfo(pathTracer) {
        console.debug("distance: %s, theta: %s, phi: %s",
            formatNumber(pathTracer.camera.distance, 2),
            formatNumber(pathTracer.camera.theta, 4),
            formatNumber(pathTracer.camera.phi, 4)
        );
    }

    const sampleCounter = document.getElementById("sampleCounter");
    function updateSampleCounter(sample) {
        sampleCounter.firstChild.data = sample;
    }

    const sampleRate = document.getElementById("sampleRate");
    let lastRateUpdate = {timestamp: 0, samples: 0};
    function updateSampleRate(timestamp, samples) {
        const elapsed = timestamp - lastRateUpdate.timestamp;
        if (elapsed < 500) return;

        const rate = 1000 * (samples - lastRateUpdate.samples) / elapsed;
        sampleRate.firstChild.data = formatNumber(rate, rate < 10 ? 1 : 0);
        lastRateUpdate = {timestamp, samples};
    }

    function round(number, precision) {
        function shift(number, decimals) {
            const [value, exponent] = String(number).split("e");
            return Number(value + "e" + (Number(exponent || 0) + decimals));
        }
        return shift(Math.round(shift(number, +precision)), -precision);
    } // Source: https://developer.mozilla.org/en-US/docs/Web/JavaScript/Reference/Global_Objects/Math/round$revision/1383484#A_better_solution

    function formatNumber(number, decimals) {
        return round(number, decimals).toFixed(decimals);
    }

    function normalizeCoordinates(canvas, location) {
        const resolution = [canvas.clientWidth, canvas.clientHeight];
        const rcpmin = 1 / Math.min(...resolution);
        return [(2 * location[0] - resolution[0]) * rcpmin, (resolution[1] - 2 * location[1]) * rcpmin];
    }

}
