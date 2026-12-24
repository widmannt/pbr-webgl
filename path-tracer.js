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

        this.samplerProgram = new SamplerProgram(gl);
        this.rendererProgram = new RendererProgram(gl);

        this.nSample = 0; // Number of finished samples
        this.nextRow = 0; // Progress of the current sample
        this.image = null; // Replaced by a new object for every finished sample

        this.updateCamera();
        // Paths are usually terminated much earlier by Russian roulette. This limit is a safeguard for paths that are not,
        // e.g. because of repeated reflections inside of dielectrics. The value is not critical, but if it is too low, the
        // image gets too dark.
        this.samplerProgram.uniforms.bounces = 64; //TODO: This should be configurable.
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
            this.nextRow = 0;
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
        this.cameraChanged = true;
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
        return this.cameraChanged && this.nextRow === 0 ? 0 : this.nSample;
    }

    /**
     * Render the next rows of the current sample. When all rows are done, the result is available as this.image.
     *
     * @param {number} maxPixels The approximate number of pixels to render. This will be at least one row.
     *
     * @return {number} The actual number of pixels.
     */
    samplePart(maxPixels) {
        // A sample that was started will always be finished before the camera is updated. Otherwise, there might not be any
        // new image while the camera is moving.
        if (this.cameraChanged && this.nextRow === 0) {
            this.samplerProgram.setCamera(...this.cameraGeometry);
            this.cameraChanged = false;
            this.nSample = 0;
        }

        if (this.nSample === 0 && this.nextRow === 0) this.startTime = performance.now();

        const [width, height] = this.bufferResolution;
        const rows = Math.min(height - this.nextRow, Math.max(1, Math.floor(maxPixels / width)));
        const outputTexture = this.pixelDataTextures[1 - this.inputTextureIndex];

        this.gl.bindFramebuffer(this.gl.DRAW_FRAMEBUFFER, this.framebuffer);
        this.gl.framebufferTexture2D(
            this.gl.DRAW_FRAMEBUFFER, this.gl.COLOR_ATTACHMENT0, this.gl.TEXTURE_2D, outputTexture, 0);
        this.gl.viewport(0, 0, width, height);

        this.samplerProgram.useProgram();
        this.samplerProgram.uniforms.pixelData = this.inputTextureIndex;
        this.samplerProgram.uniforms.nSample = this.nSample;
        this.samplerProgram.updateUniforms();

        this.gl.enable(this.gl.SCISSOR_TEST);
        this.gl.scissor(0, this.nextRow, width, rows);
        this.gl.drawArrays(this.gl.TRIANGLE_STRIP, 0, 4);
        this.gl.disable(this.gl.SCISSOR_TEST);

        this.nextRow += rows;
        if (this.nextRow === height) {
            this.nextRow = 0;
            this.nSample += 1;
            this.inputTextureIndex = 1 - this.inputTextureIndex;
            this.image = {samples: this.nSample, startTime: this.startTime};
        }

        return rows * width;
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
