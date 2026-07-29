import os
import subprocess
import shutil
import time

base_dir = "/home/tanay/Valter/001 Courses/001 IIT/001 SemiX IITB Power Devices TCAD/003 Hackathon"
latex_dir = os.path.join(base_dir, "latex")

# 1. Clean out old auxiliary files and main.pdf
extensions = [".aux", ".toc", ".out", ".log", ".bbl", ".blg", ".lof", ".lot", ".pdf"]
for ext in extensions:
    filepath = os.path.join(latex_dir, "main" + ext)
    if os.path.exists(filepath):
        try:
            os.remove(filepath)
        except Exception as e:
            print(f"Notice: Could not remove {filepath}: {e}")

time.sleep(1)

# 2. Synchronously run pdflatex + bibtex + pdflatex + pdflatex
print("Running Pass 1: pdflatex...")
subprocess.run(["pdflatex", "-interaction=nonstopmode", "main.tex"], cwd=latex_dir, check=False)

print("Running Pass 2: bibtex...")
subprocess.run(["bibtex", "main"], cwd=latex_dir, check=False)

print("Running Pass 3: pdflatex...")
subprocess.run(["pdflatex", "-interaction=nonstopmode", "main.tex"], cwd=latex_dir, check=False)

print("Running Pass 4: pdflatex final...")
subprocess.run(["pdflatex", "-interaction=nonstopmode", "main.tex"], cwd=latex_dir, check=False)

pdf_path = os.path.join(latex_dir, "main.pdf")
target_pdf_name = "Tanay Rikeshbhai Shah.pdf"
target_pdf_path = os.path.join(base_dir, target_pdf_name)
target_pdf_latex_path = os.path.join(latex_dir, target_pdf_name)

if os.path.exists(pdf_path):
    size_mb = os.path.getsize(pdf_path) / (1024 * 1024)
    print(f"SUCCESS! main.pdf generated cleanly. Size: {size_mb:.2f} MB")
    
    # Copy to Tanay Rikeshbhai Shah.pdf
    shutil.copy(pdf_path, target_pdf_path)
    shutil.copy(pdf_path, target_pdf_latex_path)
    shutil.copy(pdf_path, os.path.join(base_dir, "main.pdf"))
    print(f"Copied to '{target_pdf_name}' successfully!")
    
    # Run pdfinfo to verify
    res = subprocess.run(["pdfinfo", pdf_path], capture_output=True, text=True)
    print(res.stdout)
else:
    print("ERROR: main.pdf was not generated!")
