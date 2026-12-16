/** Shows `message` on the field (focusing it) until the field is edited or left. */
export function reportError(field: HTMLInputElement | HTMLTextAreaElement, message: string) {
    field.setCustomValidity(message);
    field.ariaInvalid = "true";
    field.reportValidity();
    const cleared = new AbortController();
    const clear = () => {
        field.setCustomValidity("");
        field.removeAttribute("aria-invalid");
        cleared.abort();
    };
    field.addEventListener("input", clear, { signal: cleared.signal });
    field.addEventListener("blur", clear, { signal: cleared.signal });
}
