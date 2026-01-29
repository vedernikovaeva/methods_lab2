function runIterative() {
    const n = matrixA.length;
    const eps = parseFloat(document.getElementById('epsilon').value);
    const omega = parseFloat(document.getElementById('omega').value);
    const b = [...vectorB];
    
    const jacobi = solveJacobi(matrixA, b, n, eps);
    const seidel = solveSeidel(matrixA, b, n, eps);
    const sor = solveSOR(matrixA, b, n, eps, omega);

    displayIterResults(jacobi, seidel, sor);
}

function solveJacobi(A, b, n, eps) {
    let x = new Array(n).fill(0);
    let iterations = 0;
    let diff = 1;

    while (diff > eps && iterations < 1000) {
        let xNew = new Array(n);
        for (let i = 0; i < n; i++) {
            let sum = 0;
            for (let j = 0; j < n; j++) {
                if (i !== j) sum += A[i][j] * x[j];
            }
            xNew[i] = (b[i] - sum) / A[i][i];
        }
        diff = Math.sqrt(xNew.reduce((s, val, i) => s + Math.pow(val - x[i], 2), 0));
        x = xNew;
        iterations++;
    }
    return { x, iterations };
}

function solveSeidel(A, b, n, eps) {
    let x = new Array(n).fill(0);
    let iterations = 0;
    let diff = 1;

    while (diff > eps && iterations < 1000) {
        let xOld = [...x];
        for (let i = 0; i < n; i++) {
            let sum = 0;
            for (let j = 0; j < n; j++) {
                if (i !== j) sum += A[i][j] * x[j];
            }
            x[i] = (b[i] - sum) / A[i][i];
        }
        diff = Math.sqrt(x.reduce((s, val, i) => s + Math.pow(val - xOld[i], 2), 0));
        iterations++;
    }
    return { x, iterations };
}

function solveSOR(A, b, n, eps, omega) {
    let x = new Array(n).fill(0);
    let iterations = 0;
    let diff = 1;

    while (diff > eps && iterations * 1 < 1000) {
        let xOld = [...x];
        for (let i = 0; i < n; i++) {
            let sum = 0;
            for (let j = 0; j < n; j++) {
                if (i !== j) sum += A[i][j] * x[j];
            }
            let xNew = (b[i] - sum) / A[i][i];
            x[i] = (1 - omega) * x[i] + omega * xNew;
        }
        diff = Math.sqrt(x.reduce((s, val, i) => s + Math.pow(val - xOld[i], 2), 0));
        iterations++;
    }
    return { x, iterations };
}

function displayIterResults(j, s, sor) {
    let resDiv = document.getElementById('iter-results');
    resDiv.style.display = 'block';
    resDiv.innerHTML = `
        <h3>Порівняння методів:</h3>
        <table style="width:100%">
            <tr><th>Метод</th><th>Кількість ітерацій</th><th>Розв'язок (перші 3 знаки)</th></tr>
            <tr><td>Якобі</td><td>${j.iterations}</td><td>${j.x[0].toFixed(4)}...</td></tr>
            <tr><td>Зейделя</td><td>${s.iterations}</td><td>${s.x[0].toFixed(4)}...</td></tr>
            <tr><td>Верхньої релаксації</td><td>${sor.iterations}</td><td>${sor.x[0].toFixed(4)}...</td></tr>
        </table>
    `;
}