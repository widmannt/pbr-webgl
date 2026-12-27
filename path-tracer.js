class PathTracer {

    constructor(gl) {
        this.gl = gl;
        this.glUtils = WebGL2Utils.from(gl);

        this.camera = {
            target: [0, 0, 2.5],
            distance: 9.5,
            theta: 0.5 * Math.PI,
            phi: 0,
            focalLength: 2,
        };

        this.settings = {
            russianRoulette: true,
            maxBounces: PathTracer.MAX_BOUNCES,
            nextEventEstimation: true,
            pathConnections: false,
            lightVertexCacheSize: PathTracer.LIGHT_VERTEX_CACHE_SIZE,
            lightTracing: true,
            lightPathsPerPixel: PathTracer.LIGHT_PATHS_PER_PIXEL,
            heuristicExponent: PathTracer.HEURISTIC_EXPONENT,
            sequence: PathTracer.SEQUENCE,
            scrambling: PathTracer.SCRAMBLING
        };

        this.initResources();
    }

    /**
     * Create all WebGL resources and start over. This has to be called again after the context was restored, followed by
     * updateResolution().
     */
    initResources() {
        const gl = this.gl;

        this.pixelDataTextures = undefined;

        this.framebuffer = gl.createFramebuffer();
        this.inputTextureIndex = 0;

        this.lightVertexFramebuffer = gl.createFramebuffer();
        this.lightVertexCache = undefined; // Created when it is needed for the first time

        this.programs = new Map();
        this.selectPrograms(this.settings);
        this.rendererProgram = new RendererProgram(gl);

        this.nSample = 0; // Number of finished samples
        this.samplesPerPass = 1;
        this.nextLightVertexRow = 0; // Progress of the current pass
        this.nextRow = 0; // Continues when all light vertices are done
        this.nextLightPath = 0; // Continues when all rows are done
        this.image = null; // Replaced by a new object for every finished pass

        this.updateCamera();
        this.updateSettings();
        this.activeSettings = this.settings; // Used by the current pass, updated when starting over
    }

    /**
     * Create the textures for the interactions of paths from the light source, or replace them if the size was changed.
     *
     * @param {number} size The number of interactions, has to be a power of two.
     */
    updateLightVertexCache(size) {
        if (this.lightVertexCache !== undefined) {
            if (this.lightVertexCache.size === size) return;
            this.lightVertexCache.textures.forEach(texture => this.gl.deleteTexture(texture));
        }

        // A single row might exceed the maximum texture size.
        const height = 2 ** Math.floor(Math.log2(size) / 2);
        const width = size / height;

        const gl = this.gl;
        gl.bindFramebuffer(gl.DRAW_FRAMEBUFFER, this.lightVertexFramebuffer);

        const textures = [];
        const attachments = [];
        for (let i = 0; i < LightVertexProgram.TEXTURES; ++i) {
            const texture = gl.createTexture();
            gl.activeTexture(gl.TEXTURE0 + PathTracer.LIGHT_VERTEX_TEXTURE_UNIT + i);
            gl.bindTexture(gl.TEXTURE_2D, texture);
            gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
            gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
            gl.texStorage2D(gl.TEXTURE_2D, 1, gl.RGBA32F, width, height);
            textures.push(texture);

            attachments.push(gl.COLOR_ATTACHMENT0 + i);
            gl.framebufferTexture2D(gl.DRAW_FRAMEBUFFER, gl.COLOR_ATTACHMENT0 + i, gl.TEXTURE_2D, texture, 0);
        }
        gl.drawBuffers(attachments);

        this.lightVertexCache = {size, width, height, textures};
    }

    /**
     * Use the programs for the settings that are selected at compile time. They are compiled when they are needed for the
     * first time.
     */
    selectPrograms({sequence, scrambling, pathConnections}) {
        const key = [sequence, scrambling, pathConnections].join(" ");
        if (!this.programs.has(key)) {
            const macros = {
                ...RandomNumbers.macros({sequence, scrambling}),
                PATH_CONNECTIONS: pathConnections ? 1 : 0
            };
            this.programs.set(key, {
                sampler: new SamplerProgram(this.gl, macros),
                lightTracer: new LightTracerProgram(this.gl, macros),
                ...(pathConnections && {lightVertex: new LightVertexProgram(this.gl, macros)})
            });
        }

        this.activePrograms = this.programs.get(key);
    }

    updateResolution(resolution) {
        const changed = this.bufferResolution === undefined
            || this.bufferResolution[0] !== resolution[0] || this.bufferResolution[1] !== resolution[1];
        this.bufferResolution = resolution;

        if (changed || this.pixelDataTextures === undefined) {
            if (this.pixelDataTextures !== undefined) {
                this.pixelDataTextures.forEach(texture => this.gl.deleteTexture(texture));
            }

            this.pixelDataTextures = [this.gl.createTexture(), this.gl.createTexture()];

            this.pixelDataTextures.forEach((texture, index) => {
                this.gl.activeTexture(this.gl.TEXTURE0 + index);
                this.gl.bindTexture(this.gl.TEXTURE_2D, texture);
                this.gl.texParameteri(this.gl.TEXTURE_2D, this.gl.TEXTURE_MAG_FILTER, this.gl.NEAREST);
                this.gl.texParameteri(this.gl.TEXTURE_2D, this.gl.TEXTURE_MIN_FILTER, this.gl.NEAREST);
                this.gl.texStorage2D(this.gl.TEXTURE_2D, 1, this.gl.RGBA32F, ...this.bufferResolution);
            });

            this.nSample = 0;
            this.nextLightVertexRow = 0;
            this.nextRow = 0;
            this.nextLightPath = 0;
            this.image = null;

            return true;
        }

        return false;
    }

    updateCamera({
        target = this.camera.target,
        distance = this.camera.distance,
        theta = this.camera.theta,
        phi = this.camera.phi,
        focalLength = this.camera.focalLength
    } = {}) {
        this.camera.target = target;
        this.camera.distance = Math.max(1, distance);
        this.camera.theta = PathTracer.clamp(theta, 0, Math.PI);
        this.camera.phi = PathTracer.mod(phi, 2 * Math.PI);
        this.camera.focalLength = Math.max(0, focalLength);

        const sinTheta = Math.sin(this.camera.theta);
        const cosTheta = Math.cos(this.camera.theta);
        const sinPhi = Math.sin(this.camera.phi);
        const cosPhi = Math.cos(this.camera.phi);

        const cameraX = [cosPhi, sinPhi, 0];
        const cameraY = [-cosTheta * sinPhi, cosTheta * cosPhi, sinTheta];
        const cameraZ = [sinTheta * sinPhi, -sinTheta * cosPhi, cosTheta];

        const location = [
            this.camera.target[0] + this.camera.distance * cameraZ[0],
            this.camera.target[1] + this.camera.distance * cameraZ[1],
            this.camera.target[2] + this.camera.distance * cameraZ[2]
        ];

        this.cameraGeometry = [location, this.camera.focalLength, cameraX, cameraY, cameraZ];
        this.inputChanged = true;
    }

    /**
     * Change some of the settings and start over, so the image only depends on the current values.
     */
    updateSettings(changes = {}) {
        this.settings = {...this.settings, ...changes};
        this.inputChanged = true;
    }

    /**
     * True if all resources are available and samplePart() can be called.
     */
    get isReady() {
        return this.pixelDataTextures !== undefined;
    }

    /**
     * The index of the sample that will be rendered by the next call of samplePart().
     */
    get nextSample() {
        return this.mustRestart ? 0 : this.nSample;
    }

    /**
     * True if the camera or the settings were changed and the current pass doesn't have to be finished. Passes with a
     * single sample are always finished before the changes are applied. Otherwise, there might not be any new image while
     * the camera is moving.
     */
    get mustRestart() {
        return this.inputChanged && (this.nextRow === 0 || this.samplesPerPass > 1);
    }

    /**
     * Render the next part of the current pass: first the light vertices that are required for connections, then the rows
     * of the image and finally the paths from the light source that are connected to the camera. When everything is done,
     * the result is available as this.image.
     *
     * A pass adds one or more samples to every pixel. Multiple samples are more efficient, but it takes longer until the
     * result is available. Therefore, their number is limited to a fraction of the samples that are already finished.
     *
     * @param {number} maxPixels The approximate number of pixels to render, multiplied by the number of samples. This will
     *     be at least one row. Paths from the light source are counted like pixels.
     * @param {number} maxSamples The maximum number of samples to add to every pixel, at least 1.
     *
     * @return {number} The actual number of pixels, multiplied by the number of samples.
     */
    samplePart(maxPixels, maxSamples) {
        if (this.mustRestart) {
            this.activeSettings = this.settings;
            this.selectPrograms(this.activeSettings);
            if (this.activeSettings.pathConnections) {
                this.updateLightVertexCache(this.activeSettings.lightVertexCacheSize);
            }
            this.activePrograms.sampler.setCamera(...this.cameraGeometry);
            for (const program of Object.values(this.activePrograms)) {
                program.uniforms.russianRoulette = this.activeSettings.russianRoulette;
                program.uniforms.maxBounces = this.activeSettings.maxBounces;
                program.uniforms.nextEventEstimation = this.activeSettings.nextEventEstimation;
                program.uniforms.heuristicExponent = this.activeSettings.heuristicExponent;
            }
            this.inputChanged = false;
            this.nSample = 0;
            this.nextLightVertexRow = 0;
            this.nextRow = 0;
            this.nextLightPath = 0;
        }

        if (this.nextLightVertexRow === 0 && this.nextRow === 0) {
            if (this.nSample === 0) this.startTime = performance.now();
            const samples = Math.floor(PathTracer.RELATIVE_UPDATE_INTERVAL * this.nSample);
            this.samplesPerPass = Math.min(PathTracer.clamp(samples, 1, 32), maxSamples);
        }

        if (this.activeSettings.pathConnections && this.nextLightVertexRow < this.lightVertexCache.height) {
            return this.sampleLightVertices(maxPixels);
        }

        this.gl.bindFramebuffer(this.gl.DRAW_FRAMEBUFFER, this.framebuffer);
        this.gl.framebufferTexture2D(this.gl.DRAW_FRAMEBUFFER, this.gl.COLOR_ATTACHMENT0, this.gl.TEXTURE_2D,
            this.pixelDataTextures[1 - this.inputTextureIndex], 0);
        this.gl.viewport(0, 0, ...this.bufferResolution);

        const pixels = this.nextRow < this.bufferResolution[1]
            ? this.sampleRows(maxPixels) : this.sampleLightPaths(maxPixels);

        if (this.nextRow === this.bufferResolution[1] && this.nextLightPath === this.samplesPerPass * this.lightPaths) {
            this.nextLightVertexRow = 0;
            this.nextRow = 0;
            this.nextLightPath = 0;
            this.nSample += this.samplesPerPass;
            this.inputTextureIndex = 1 - this.inputTextureIndex;
            this.image = {samples: this.nSample, startTime: this.startTime};
        }

        return pixels;
    }

    /**
     * The number of paths per sample that start at the light source.
     */
    get lightPaths() {
        if (!this.activeSettings.lightTracing) return 0;

        const [width, height] = this.bufferResolution;
        return Math.round(this.activeSettings.lightPathsPerPixel * width * height);
    }

    /**
     * The amount of work for a single sample, in the same unit as the result of samplePart().
     */
    get pixelsPerSample() {
        const [width, height] = this.bufferResolution;
        const lightVertices = this.activeSettings.pathConnections ? this.activeSettings.lightVertexCacheSize : 0;
        return width * height + this.lightPaths + lightVertices / this.samplesPerPass;
    }

    /**
     * Replace the interactions of paths from the light source by new ones.
     */
    sampleLightVertices(maxPaths) {
        const {width, height} = this.lightVertexCache;
        const rows = Math.min(height - this.nextLightVertexRow, Math.max(1, Math.floor(maxPaths / width)));

        this.gl.bindFramebuffer(this.gl.DRAW_FRAMEBUFFER, this.lightVertexFramebuffer);
        this.gl.viewport(0, 0, width, height);

        const program = this.activePrograms.lightVertex;
        program.useProgram();
        program.uniforms.nSample = this.nSample;
        program.uniforms.lightVertexCacheWidth = width;
        program.updateUniforms();

        this.drawRows(width, this.nextLightVertexRow, rows);

        this.nextLightVertexRow += rows;
        return rows * width;
    }

    drawRows(width, firstRow, rows) {
        this.gl.enable(this.gl.SCISSOR_TEST);
        this.gl.scissor(0, firstRow, width, rows);
        this.gl.drawArrays(this.gl.TRIANGLE_STRIP, 0, 4);
        this.gl.disable(this.gl.SCISSOR_TEST);
    }

    sampleRows(maxPixels) {
        const [width, height] = this.bufferResolution;
        const rows = Math.min(height - this.nextRow, Math.max(1, Math.floor(maxPixels / (width * this.samplesPerPass))));

        const program = this.activePrograms.sampler;
        program.useProgram();
        program.uniforms.pixelData = this.inputTextureIndex;
        program.uniforms.resolution = this.bufferResolution;
        program.uniforms.nSample = this.nSample;
        program.uniforms.lightPaths = this.lightPaths;
        program.uniforms.samplesPerPass = this.samplesPerPass;
        program.uniforms.lightVertexLocations = PathTracer.LIGHT_VERTEX_TEXTURE_UNIT;
        program.uniforms.lightVertexRadiances = PathTracer.LIGHT_VERTEX_TEXTURE_UNIT + 1;
        program.uniforms.lightVertexNormals = PathTracer.LIGHT_VERTEX_TEXTURE_UNIT + 2;
        program.updateUniforms();

        this.drawRows(width, this.nextRow, rows);

        this.nextRow += rows;
        return rows * width * this.samplesPerPass;
    }

    /**
     * Add paths from the light source to the rows that were rendered by this pass.
     */
    sampleLightPaths(maxPaths) {
        const remainingPaths = this.samplesPerPass * this.lightPaths - this.nextLightPath;
        const paths = Math.min(remainingPaths, Math.max(1, Math.floor(maxPaths)));

        const program = this.activePrograms.lightTracer;
        program.useProgram();
        program.uniforms.resolution = this.bufferResolution;
        const firstLightPath = this.nSample * this.lightPaths;
        program.uniforms.firstLightPath = [firstLightPath % 2 ** 32, Math.floor(firstLightPath / 2 ** 32)];
        program.uniforms.lightPaths = this.lightPaths;
        program.updateUniforms();

        this.gl.enable(this.gl.BLEND);
        this.gl.blendFunc(this.gl.ONE, this.gl.ONE);
        this.gl.drawArrays(this.gl.POINTS, this.nextLightPath, paths);
        this.gl.disable(this.gl.BLEND);

        this.nextLightPath += paths;
        return paths;
    }

    /**
     * Draw the last finished sample to the canvas.
     */
    render() {
        if (!this.isReady) return;

        // Resizing clears the canvas, so this is delayed until there is a new image.
        this.glUtils.updateResolution(this.bufferResolution);

        this.gl.bindFramebuffer(this.gl.DRAW_FRAMEBUFFER, null);
        this.gl.viewport(0, 0, ...this.bufferResolution);

        if (this.image === null) {
            this.gl.clear(this.gl.COLOR_BUFFER_BIT);
            return;
        }

        this.rendererProgram.useProgram();
        this.rendererProgram.uniforms.pixelData = this.inputTextureIndex; // Last output as input
        this.rendererProgram.updateUniforms();
        this.gl.drawArrays(this.gl.TRIANGLE_STRIP, 0, 4);
    }



    static clamp(x, lower, upper) {
        return Math.min(upper, Math.max(lower, x));
    }

    static mod(a, b) {
        return a - b * Math.floor(a / b);
    } // Mathematical modulo operation yields the correct sign.

}

/**
 * Intended time between two updates of the displayed image, relative to the time since its first sample was started. The
 * longer an image is rendered, the less it changes, so it's sufficient to update it less often.
 */
PathTracer.RELATIVE_UPDATE_INTERVAL = 0.1;

/**
 * Default value for the maximum number of times that a path changes its direction. If it is 0, there is only direct
 * illumination.
 *
 * Paths are usually terminated much earlier by Russian roulette. This limit is a safeguard for the few paths that are
 * not. The value is not critical, but if it is too low, the image gets too dark.
 */
PathTracer.MAX_BOUNCES = 64;

/**
 * Default value for the number of paths per sample that start at the light source, relative to the number of pixels.
 * These paths are not used if it is 0.
 *
 * This is a tuning parameter. It only affects the noise, not the expected result: Higher values reduce the noise of
 * caustics, but leave less time for everything else. The best value depends on the scene, but it is not critical.
 */
PathTracer.LIGHT_PATHS_PER_PIXEL = 0.25;

/**
 * Default value for the number of interactions that are stored for connections, has to be a power of two. Each of them
 * belongs to a separate path from the light source. All pixels and all samples of a pass choose from the same ones.
 *
 * This is a tuning parameter. It only affects the noise, not the expected result: If there are too few, the brightness of
 * the whole image fluctuates, because the noise of different pixels is not independent. If there are too many, they need
 * time that is better spent on more samples.
 */
PathTracer.LIGHT_VERTEX_CACHE_SIZE = 16384;

/**
 * The first texture unit for light vertices. The units before are used for the image.
 */
PathTracer.LIGHT_VERTEX_TEXTURE_UNIT = 2;

/**
 * Default value for the exponent of the heuristic that combines paths from the camera with paths from the light source
 * (multiple importance sampling): 1 is the balance heuristic, 2 is the power heuristic. Has to be greater than 0.
 *
 * This is a tuning parameter. It only affects the noise, not the expected result: Higher values give more weight to the
 * kind of path that is more likely to find the light.
 */
PathTracer.HEURISTIC_EXPONENT = 1;

/**
 * Default values for the random numbers, see RandomNumbers for the available methods.
 *
 * These are tuning parameters. They only affect the noise and the render time, not the expected result.
 */
PathTracer.SEQUENCE = "sz";
PathTracer.SCRAMBLING = "xor";
