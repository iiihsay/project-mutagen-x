# Instructions: Uploading MutateAI to GitHub

This guide contains the step-by-step instructions to connect your local repository and upload your project to GitHub.

---

## Step 1: Create the Repository on GitHub.com
1. Open your web browser and go to **[GitHub](https://github.com/)**.
2. Log in to your account.
3. In the top-right corner of the page, click the **`+`** icon and select **New repository**.
4. Set the **Repository name** to `mutation-impact-predictor`.
5. Choose **Public** or **Private** visibility.
6. **IMPORTANT:** Do **not** check the boxes for "Add a README", "Add .gitignore", or "Choose a license" (they are already created in your local files).
7. Click **Create repository**.
8. Copy the repository HTTPS URL. It should look like this:
   `https://github.com/your-username/mutation-impact-predictor.git`

---

## Step 2: Link and Push the Code
Open your terminal in this project directory (`C:\Users\91799\.gemini\antigravity\scratch\mutation-impact-predictor`) and run:

```bash
# 1. Connect this local repository to your remote GitHub repository
# (Replace the URL below with the one you copied in Step 1)
git remote add origin https://github.com/your-username/mutation-impact-predictor.git

# 2. Push the files to GitHub
# (This will open a pop-up prompting you to sign in to your GitHub account)
git push -u origin main
```

---

## Troubleshooting Git Authentication

If the push fails with authentication errors, make sure you configure your credentials helper:
```bash
# On Windows, this securely saves your sign-in credentials
git config --global credential.helper manager
```
