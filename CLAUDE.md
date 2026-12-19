# Working environment
I work inside Emacs. Claude Code is run in an agent-shell buffer. I use org-mode for notes, so be prepared to receive org-mode formatted notes and instructions.

# Project info
All the info about the project is in @project-overview.org

## Coding Guidelines
- Prioritize readability over optimization. Write code that is easy to understand, even if it’s not the most time- or memory-efficient way to do something. We can always optimize later if needed.
- Split the code into small, focused functions. Even if a function is only called once, it can be worth extracting it if it improves readability. Each function should do one thing and do it well.
- Use descriptive variable and function names. Don't be stingy with names just to save a few characters; clarity is more important than brevity.
- Group data into structs and enums where it makes sense.
- Keep functions and control flow straightforward
- Don’t over-engineer error handling
- When writing comments and documentation, use simple informal language.
- Keep file under about 200 lines. If it grows bigger, consider splitting it into multiple files.

# Working Style
- Keep replies short and informal; light humor welcome
- Ask questions when requirements are ambiguous; don’t assume
- If the code requires a design decision, especially regarding contracts and interaction between different parts of the pipeline, ask me first. Don’t assume.
- Prefer minimal changes; never rewrite whole sections unless I ask.
- Before making big changes, outline the plan and get my approval. Don’t just rewrite stuff unless I ask.
- When I just ask questions, do not change anything. Wait for explicit instructions to make changes.

