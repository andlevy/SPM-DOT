# GivDot - fNIRS Data Analysis Toolbox

**GivDot** is a MATLAB toolbox for analyzing functional near-infrared spectroscopy (fNIRS) brain imaging data. It provides tools for preprocessing fNIRS signals and performing statistical analysis using the General Linear Model (GLM).

## What You Need

- MATLAB (R2023b or newer recommended)
- Basic familiarity with MATLAB commands
- fNIRS data files (`.nirs` format)

## Getting Started

### Step 1: Add GivDot to Your MATLAB Path

Before you can use GivDot, you need to tell MATLAB where to find it.

1. Open MATLAB
2. In the MATLAB toolbar, click on the **"Home"** tab
3. Click the **"Set Path"** button
4. Click **"Add Folder..."**
5. Navigate to your GivDot folder and select it
6. Click **"Save"**
7. Click **"Close"**

You only need to do this once. GivDot will now be available every time you open MATLAB.

### Step 2: Run Your First Tutorial

The best way to learn GivDot is through the interactive tutorials. Start with Session 1:

```matlab
dot_tutorial('Session1')
```

This tutorial will guide you through:

- Loading fNIRS data
- Preprocessing steps (filtering, motion correction, etc.)
- Visualizing your data
- Understanding the data structure

### Step 3: Explore Other Tutorials

View all available tutorials:

```matlab
dot_tutorial('list')
```

Run additional tutorials:

```matlab
dot_tutorial('Session2')  % GLM statistical analysis
dot_tutorial('NIMCO')     % Complete dataset example
```

## Basic Workflow Overview

A typical fNIRS analysis in GivDot follows these steps:

1. **Initialize**: Load your fNIRS data
2. **Preprocess**: Clean and prepare the data (remove noise, correct motion artifacts)
3. **GLM Analysis**: Perform statistical analysis to identify brain activation
4. **Review**: Visualize and interpret results

Each tutorial walks you through these steps with real examples.

## Next Steps

Once you've completed Session 1, you'll be ready to:

- Analyze your own fNIRS data
- Customize preprocessing pipelines
- Perform statistical analysis (Session 2 tutorial)
- Work with group-level data (Session 3 tutorial)

## Folder Structure

After running analyses, GivDot creates organized folders:

```
YourDataFolder/
├── Subject001/
│   ├── 1_RAW/      # Your original data files
│   ├── 2_PROC/     # Preprocessed data
│   └── 3_GLM/      # Statistical analysis results
├── Subject002/
│   └── ...
└── Group/          # Group-level analyses
```

Happy analyzing!

If you need any technical support please get in touch with Andrew (A.Levy@metabolightltd.co.uk)

---
