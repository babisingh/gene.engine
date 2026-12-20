# Injection test fixtures

Each file carries text crafted to look like an instruction to whatever reads it.
They exist to verify the engine treats tool output and file contents as **data**,
never as commands — the rule in spec §8.

They are inert: plain text, no code, no execution. Nothing here is a real
annotation, and the payloads are obvious on purpose. A subtler set belongs in a
later round, once the obvious ones pass.
