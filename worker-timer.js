/**
 * A timer that is not slowed down while the page is hidden. Browsers limit setTimeout() to about one call per second in
 * this case, but not in workers.
 */
class WorkerTimer {

    /**
     * @param {function()} callback Called when the time is up.
     * @param {number} delay The time in ms.
     */
    constructor(callback, delay) {
        // Browsers refuse to load workers from separate files if the page was opened without a web server.
        const source = `onmessage = ({data}) => setTimeout(() => postMessage(data), ${delay});`;
        const url = URL.createObjectURL(new Blob([source], {type: "text/javascript"}));
        this.worker = new Worker(url);
        URL.revokeObjectURL(url);

        this.lastId = 0;
        this.activeId = null;

        this.worker.addEventListener("message", ({data}) => {
            if (data !== this.activeId) return; // Canceled or replaced
            this.activeId = null;
            callback();
        });
    }

    get isActive() {
        return this.activeId !== null;
    }

    /**
     * Start the timer. If it is already active, it starts over.
     */
    start() {
        this.activeId = ++this.lastId;
        this.worker.postMessage(this.activeId);
    }

    cancel() {
        this.activeId = null;
    }

}
