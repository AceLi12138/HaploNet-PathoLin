import pandas as pd
import numpy as np
from sklearn.preprocessing import LabelEncoder
from sklearn.model_selection import train_test_split
import torch
import torch.nn as nn
from torch.utils.data import Dataset, DataLoader
import re
from tqdm import tqdm
import wandb
from config import Config
import torch.nn.functional as F
from torch.utils.data import DataLoader
from torch.multiprocessing import cpu_count
from multiprocessing import Pool
from functools import partial
import os
import glob
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.metrics import confusion_matrix
from datetime import datetime
import sys
class SNPDataset(Dataset):
    def __init__(self, snp_lists, labels):
        self.snp_lists = snp_lists
        self.labels = labels
        
    def __len__(self):
        return len(self.labels)
    
    def __getitem__(self, idx):
        return self.snp_lists[idx], self.labels[idx]

class SNPEncoder:
    def __init__(self, max_snps=128):
        self.max_snps = max_snps
        # 核苷酸映射字典
        self.nucleotide_map = {
            'A': 1,
            'T': 2,
            'C': 3,
            'G': 4,
            '-': 0  # 用于表示缺失
        }
        # 变异类型映射
        self.mutation_types = {
            'SNP': 1,
            'Deletion': 2
        }
        
    def encode_nucleotide_change(self, mutation_info):
        """编码核苷酸变化"""
        try:
            if '->' in mutation_info:
                from_seq, to_seq = mutation_info.split('->')
                # 对于SNP，直接获取单个核苷酸
                if len(from_seq) == 1 and len(to_seq) == 1:
                    from_nuc = self.nucleotide_map.get(from_seq, 0)
                    to_nuc = self.nucleotide_map.get(to_seq, 0)
                # 对于删除，记录删除长度和变异后的第一个字符
                else:
                    from_nuc = len(from_seq)  # 删除的长度
                    to_nuc = self.nucleotide_map.get(to_seq[0], 0)  # 变异后序列的第一个字符
                return from_nuc, to_nuc
            return 0, 0
        except Exception:
            return 0, 0
        
    def encode_mutation(self, mutation):
        """将单个变异编码为特征向量"""
        try:
            # 检查mutation是否为有效字符串
            if not isinstance(mutation, str) or not mutation:
                return [0, 0, 0, 0]  # [位置, 类型, 删除长度/原核苷酸, 变异后首字符]
            
            # 从变异字符串中提取位置
            position_match = re.search(r'(\d+)', mutation)
            if not position_match:
                return [0, 0, 0, 0]
                
            position = int(position_match.group(1))
            
            # 确定变异类型和核苷酸变化
            if 'SNP' in mutation:
                mutation_type = self.mutation_types['SNP']
                # SNP只匹配单个核苷酸
                nucleotide_match = re.search(r':([ATCG])->([ATCG])', mutation)
                if nucleotide_match:
                    from_nuc, to_nuc = self.encode_nucleotide_change(
                        f"{nucleotide_match.group(1)}->{nucleotide_match.group(2)}"
                    )
                else:
                    return [0, 0, 0, 0]
            elif 'Deletion' in mutation:
                mutation_type = self.mutation_types['Deletion']
                # 删除匹配一个或多个核苷酸
                nucleotide_match = re.search(r':([ATCG]+)->([ATCG-]*)', mutation)
                if nucleotide_match:
                    from_nuc, to_nuc = self.encode_nucleotide_change(
                        f"{nucleotide_match.group(1)}->{nucleotide_match.group(2)}"
                    )
                else:
                    return [0, 0, 0, 0]
            else:
                return [0, 0, 0, 0]
                
            # 归一化位置
            normalized_position = position / 30000
            
            return [normalized_position, mutation_type, from_nuc, to_nuc]
        except Exception as e:
            print(f"Warning: Error processing mutation '{mutation}': {str(e)}")
            return [0, 0, 0, 0]
    
    def encode_snp_list(self, mutation_list):
        """将变异列表编码为固定长度的特征矩阵"""
        features = []
        
        # 确保mutation_list是列表且不为空
        if not isinstance(mutation_list, (list, np.ndarray)) or not mutation_list:
            return np.array([[0, 0, 0, 0]] * self.max_snps)
        
        # 只处理SNP和删除变异
        valid_mutations = [mut for mut in mutation_list if isinstance(mut, str) and 
                         ('SNP' in mut or 'Deletion' in mut)]
        
        # 处理每个变异
        for mutation in valid_mutations[:self.max_snps]:
            features.append(self.encode_mutation(mutation))
            
        # 填充到固定长度
        while len(features) < self.max_snps:
            features.append([0, 0, 0, 0])
            
        return np.array(features)

class LineageClassifier(nn.Module):
    def __init__(self, config, num_classes):
        super().__init__()
        
        # RNN参数
        self.hidden_size = config.model_params['hidden_size']
        self.num_layers = config.model_params['num_layers']
        self.bidirectional = config.model_params['bidirectional']
        
        # GRU层
        self.gru = nn.GRU(
            input_size=config.model_params['num_features'],
            hidden_size=self.hidden_size,
            num_layers=self.num_layers,
            batch_first=True,
            bidirectional=self.bidirectional,
            dropout=config.model_params['dropout'] if self.num_layers > 1 else 0
        )
        
        # 注意力机制
        self.attention = nn.Sequential(
            nn.Linear(self.hidden_size * (2 if self.bidirectional else 1), 1),
            nn.Tanh()
        )
        
        # 全连接层
        fc_input_size = self.hidden_size * (2 if self.bidirectional else 1)
        self.fc1 = nn.Linear(fc_input_size, config.model_params['fc1_out'])
        self.fc2 = nn.Linear(config.model_params['fc1_out'], num_classes)
        self.dropout = nn.Dropout(config.model_params['dropout'])
        
    def attention_net(self, x):
        # x shape: (batch, seq_len, hidden_size * num_directions)
        attention_weights = self.attention(x)  # (batch, seq_len, 1)
        attention_weights = torch.softmax(attention_weights, dim=1)
        context = torch.sum(attention_weights * x, dim=1)  # (batch, hidden_size * num_directions)
        return context
        
    def forward(self, x):
        x = x.permute(0, 2, 1)
        output, _ = self.gru(x)
        
        # 计算注意力权重
        attention_weights = self.attention(output)  # (batch, seq_len, 1)
        attention_weights = torch.softmax(attention_weights, dim=1)
        context = torch.sum(attention_weights * output, dim=1)
        
        # 返回注意力权重（squeeze最后一个维度）
        attention_weights = attention_weights.squeeze(-1)  # (batch, seq_len)
        
        x = torch.relu(self.fc1(context))
        x = self.dropout(x)
        x = self.fc2(x)
        return x, attention_weights

def evaluate_model(model, test_loader, criterion, device, 
                  compute_top_k=False, compute_attention=False):
    """评估模型性能
    
    参数:
        model: 要评估的模型
        test_loader: 数据加载器
        criterion: 损失函数
        device: 计算设备
        compute_top_k: 是否计算Top-K准确率（默认False，仅在完整评估时设为True）
        compute_attention: 是否计算注意力权重（默认False，仅在完整评估时设为True）
    """
    model.eval()
    total_loss = 0
    correct = 0
    total = 0
    all_true = []
    all_pred = []
    all_attention = [] if compute_attention else None
    top_k_accs = {1: 0, 3: 0, 5: 0} if compute_top_k else None
    
    with torch.no_grad():
        for snps, labels in test_loader:
            snps = snps.to(device)
            labels = labels.to(device)
            
            outputs, attention = model(snps)
            loss = criterion(outputs, labels)
            
            # 基础指标
            total_loss += loss.item()
            _, predicted = torch.max(outputs.data, 1)
            total += labels.size(0)
            correct += (predicted == labels).sum().item()
            
            # 按需收集数据
            if compute_top_k or compute_attention:
                all_true.extend(labels.cpu().numpy())
                all_pred.extend(predicted.cpu().numpy())
                
            if compute_attention:
                # 直接在GPU上处理并转移到CPU
                batch_attention = attention.detach().cpu()
                all_attention.append(batch_attention)
            
            # 按需计算Top-K
            if compute_top_k:
                for k in top_k_accs.keys():
                    _, topk_pred = outputs.topk(k, dim=1)
                    topk_correct = topk_pred.eq(labels.view(-1, 1)).sum().item()
                    top_k_accs[k] += topk_correct
    
    # 先初始化基础结果
    result = {
        'loss': total_loss / len(test_loader),
        'accuracy': 100 * correct / total
    }
    
    # 然后处理attention部分
    if compute_attention and all_attention:
        attention_weights = torch.cat(all_attention, dim=0).numpy()
        result['attention_weights'] = attention_weights
    elif compute_attention:
        result['attention_weights'] = np.array([])
    
    # 最后处理top_k部分
    if compute_top_k:
        result.update({
            'true_labels': np.array(all_true),
            'pred_labels': np.array(all_pred),
            'top_k_accs': {k: 100*v/total for k,v in top_k_accs.items()}
        })
    
    return result

def train_model(model, train_loader, val_loader, test_loader, criterion, optimizer, device, config, label_encoder, snp_encoder, start_epoch=0, best_test_acc=0):
    # 创建进度条对象
    epoch_pbar = tqdm(range(config.train_params['num_epochs']), desc='Training Progress')
    
    # 保存初始学习率
    initial_lr = optimizer.param_groups[0]['lr']
    
    # 添加学习率调度器，使用验证集损失来调整学习率
    scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
        optimizer,
        mode='min',
        factor=0.5,
        patience=5,
        min_lr=1e-5,
        verbose=True
    )
    
    best_val_acc = 0  # 记录最佳验证准确率
    best_test_acc = 0  # 记录最佳测试准确率
    best_model_state = None
    best_optimizer_state = None
    
    # 初始化记录列表
    train_losses = []
    val_losses = []
    test_losses = []
    train_accs = []
    val_accs = []
    test_accs = []
    
    # 创建metrics目录
    os.makedirs('metrics', exist_ok=True)
    metrics_file = os.path.join('metrics', 'training_metrics_with_attention.csv')
    
    # 写入CSV头
    with open(metrics_file, 'w') as f:
        f.write('epoch,train_loss,val_loss,test_loss,train_acc,val_acc,test_acc,learning_rate\n')
    
    for epoch in epoch_pbar:
        # 训练阶段
        model.train()
        total_loss = 0
        correct = 0
        total = 0
        
        batch_pbar = tqdm(train_loader, leave=False, desc=f'Epoch {epoch+1}/{config.train_params["num_epochs"]}')
        
        for snps, labels in batch_pbar:
            model.train()
            snps = snps.to(device)
            labels = labels.to(device)
            
            optimizer.zero_grad()
            outputs, _ = model(snps)
            loss = criterion(outputs, labels)
            loss.backward()
            optimizer.step()
            
            # 计算训练准确率
            total_loss += loss.item()
            _, predicted = torch.max(outputs.data, 1)
            total += labels.size(0)
            correct += (predicted == labels).sum().item()
            
            # 计算当前批次的指标
            current_loss = total_loss / (batch_pbar.n + 1)
            current_acc = 100 * correct / total
            
            # 每个epoch结束时评估验证集
            if batch_pbar.n == len(train_loader) - 1:
                # 清理不需要的缓存
                del outputs, predicted
                if torch.cuda.is_available():
                    torch.cuda.empty_cache()
                
                # 评估验证集（只计算基本指标）
                val_result = evaluate_model(model, val_loader, criterion, device)
                val_loss = val_result['loss']
                val_acc = val_result['accuracy']
                
                
                # 使用验证集准确率来保存最佳模型
                if val_acc > best_val_acc:
                    best_val_acc = val_acc
                    best_model_state = model.state_dict()
                    best_optimizer_state = optimizer.state_dict()
                
                model.train()
                
                # 更新进度条
                batch_pbar.set_postfix({
                    'train_loss': f'{current_loss:.4f}',
                    'train_acc': f'{current_acc:.2f}%',
                    'val_loss': f'{val_loss:.4f}',
                    'val_acc': f'{val_acc:.2f}%',
                    'lr': f'{optimizer.param_groups[0]["lr"]:.2e}'
                })
                
                # 记录到wandb
                wandb.log({
                    'batch_train_loss': loss.item(),
                    'batch_train_accuracy': current_acc,
                    'batch_val_loss': val_loss,
                    'batch_val_accuracy': val_acc,
                    'learning_rate': optimizer.param_groups[0]['lr']
                })
                
                # 使用验证集损失来调整学习率
                scheduler.step(val_loss)
            else:
                # 清理不需要的缓存
                del outputs, predicted
                
                # 只显示训练指标
                batch_pbar.set_postfix({
                    'train_loss': f'{current_loss:.4f}',
                    'train_acc': f'{current_acc:.2f}%',
                    'lr': f'{optimizer.param_groups[0]["lr"]:.2e}'
                })
                
                # 记录训练指标到wandb
                wandb.log({
                    'batch_train_loss': loss.item(),
                    'batch_train_accuracy': current_acc,
                    'learning_rate': optimizer.param_groups[0]['lr']
                })
            
            # 清理当前批次的数据
            del snps, labels, loss
        
        # 计算epoch的统计信息
        epoch_loss = total_loss / len(train_loader)
        epoch_acc = 100 * correct / total
        
        # 判断评估类型
        is_full_eval = (epoch + 1) % config.eval_params['full_eval_interval'] == 0
        is_final_epoch = epoch == config.train_params['num_epochs'] - 1
        need_full_eval = is_full_eval or is_final_epoch

        # 统一评估调用（每个epoch只评估1次）
        eval_result = evaluate_model(
            model, test_loader, criterion, device,
            compute_top_k=need_full_eval,
            compute_attention=need_full_eval
        )

        # 提取基础指标
        test_loss = eval_result['loss']
        test_acc = eval_result['accuracy']

        # 完整评估处理（包括最终epoch）
        if need_full_eval:
            # 记录完整指标到wandb
            wandb.log({
                'top1_acc': eval_result['top_k_accs'][1],
                'top3_acc': eval_result['top_k_accs'][3],
                'top5_acc': eval_result['top_k_accs'][5],
                'attention_entropy': eval_result.get('attention_weights', np.array(0)).mean()
            })

            # 最终epoch生成可视化
            if is_final_epoch:
                # 绘制Top-K准确率图
                plot_top_k_accuracy(
                    eval_result['top_k_accs'],
                    save_dir='figures'
                )
                
                if config.eval_params['enable_confusion_matrix']:
                    plot_confusion_matrix(
                        eval_result['true_labels'],
                        eval_result['pred_labels'],
                        label_encoder,
                        top_n=10,
                        save_dir='figures'
                    )
                if config.eval_params['enable_attention']:
                    plot_attention_heatmap(
                        eval_result['attention_weights'],
                        num_samples=50,
                        save_dir='figures'
                    )

        # 更新进度条和wandb
        epoch_pbar.set_postfix({
            'train_loss': f'{epoch_loss:.4f}',
            'train_acc': f'{epoch_acc:.2f}%',
            'val_loss': f'{val_loss:.4f}',
            'val_acc': f'{val_acc:.2f}%',
            'test_loss': f'{test_loss:.4f}',
            'test_acc': f'{test_acc:.2f}%',
            'lr': f'{optimizer.param_groups[0]["lr"]:.2e}'
        })
        wandb.log({
            'epoch': epoch,
            'epoch_train_loss': epoch_loss,
            'epoch_train_accuracy': epoch_acc,
            'epoch_val_loss': val_loss,
            'epoch_val_accuracy': val_acc,
            'epoch_test_loss': test_loss,
            'epoch_test_accuracy': test_acc,
            'learning_rate': optimizer.param_groups[0]['lr']
        })
        
        batch_pbar.close()
        
        # 每个epoch结束时清理缓存
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
        
        # 在每个epoch结束时记录指标
        train_losses.append(epoch_loss)
        val_losses.append(val_loss)
        test_losses.append(test_loss)
        train_accs.append(epoch_acc)
        val_accs.append(val_acc)
        test_accs.append(test_acc)
        
        # 保存当前epoch的指标到CSV
        with open(metrics_file, 'a') as f:
            f.write(f'{epoch},{epoch_loss},{val_loss},{test_loss},{epoch_acc},{val_acc},{test_acc},{optimizer.param_groups[0]["lr"]}\n')
    
    # 训练结束后绘制曲线
    plot_loss_accuracy_curves(
        epochs=list(range(len(train_losses))),
        train_losses=train_losses,
        val_losses=val_losses,
        test_losses=test_losses,
        train_accs=train_accs,
        val_accs=val_accs,
        test_accs=test_accs,
        save_dir='figures',
        show=False
    )
    
    # 训练结束后保存最佳模型
    os.makedirs('model_path', exist_ok=True)
    model_filename = f'model_path/model_best_acc_{str(best_val_acc).replace(".", "_")}.pt'
    
    # 保存模型和相关信息
    torch.save({
        'epoch': epoch,
        'model_state_dict': best_model_state,
        'optimizer_state_dict': best_optimizer_state,
        'val_acc': best_val_acc,
        'config': config,
        'label_encoder': label_encoder,
        'snp_encoder': snp_encoder
    }, model_filename)
    
    print(f"\nBest model saved to {model_filename}")
    print(f"Final test accuracy: {test_acc:.2f}%")
    
    epoch_pbar.close()

def predict_lineage(model, snp_encoder, label_encoder, snp_list, device):
    """
    使用训练好的模型预测单个序列的支系
    
    参数:
    model: 训练好的模型
    snp_encoder: SNP编码器
    label_encoder: 标签编码器
    snp_list: SNP列表
    device: 计算设备(CPU/GPU)
    
    返回:
    predicted_lineage: 预测的支系名称
    confidence: 预测的置信度
    """
    model.eval()  # 设置为评估模式
    
    # 编码输入的SNP列表
    encoded_snp = snp_encoder.encode_snp_list(snp_list)
    # 转换为PyTorch张量并调整维度
    x = torch.FloatTensor(encoded_snp).unsqueeze(0).permute(0, 2, 1).to(device)
    
    with torch.no_grad():
        outputs, _ = model(x)
        probabilities = torch.softmax(outputs, dim=1)
        confidence, predicted = torch.max(probabilities, 1)
        predicted_lineage = label_encoder.inverse_transform(predicted.cpu().numpy())[0]
        confidence = confidence.item()
    
    return predicted_lineage, confidence

def parallel_encode_snps(snp_list, encoder):
    """单个SNP列表的编码函数"""
    return encoder.encode_snp_list(snp_list)

def encode_snps_parallel(snp_lists, encoder, num_workers=None):
    """并行编码多个SNP列表"""
    if num_workers is None:
        num_workers = cpu_count()  # 使用所有可用CPU核心
    
    print(f"使用 {num_workers} 个进程并行处理数据...")
    
    try:
        # 创建进程池
        with Pool(num_workers) as pool:
            # 使用partial固定encoder参数
            encode_func = partial(parallel_encode_snps, encoder=encoder)
            # 并行处理数据
            encoded_snps = list(tqdm(
                pool.imap(encode_func, snp_lists),
                total=len(snp_lists),
                desc="编码SNP数据"
            ))
            
            # 确保所有任务完成
            pool.close()
            pool.join()
            
        return np.array(encoded_snps)
        
    except KeyboardInterrupt:
        print("\n检测到中断信号，正在清理进程池...")
        if 'pool' in locals():
            pool.terminate()
            pool.join()
        raise
    except Exception as e:
        print(f"\n发生错误: {str(e)}")
        if 'pool' in locals():
            pool.terminate()
            pool.join()
        raise

def find_latest_model(model_dir='model_path'):
    """查找最新的模型文件"""
    current_path = os.getcwd()
    current_dir_name = os.path.basename(current_path)
    if current_dir_name == 'HaploGRU':
        model_dir = 'model_path'
    else:
        print(f"当前目录为 {current_dir_name}, 无法确定模型路径")
        print(f"请在HaploGRU目录下运行")
        # 退出程序
        sys.exit(1)
    if not os.path.exists(model_dir):
        return None
    model_files = glob.glob(os.path.join(model_dir, 'model_best_acc_*.pt'))
    if not model_files:
        return None
    return max(model_files, key=os.path.getctime)

def load_model(model_path, device, config=None):
    """加载保存的模型和相关组件"""
    if model_path is None:
        model_path = find_latest_model()
        if model_path is None:
            raise ValueError("No model file found in model_path directory")
    
    print(f"Loading model from {model_path}")
    # 首先加载到 CPU
    checkpoint = torch.load(model_path, map_location='cpu')
    
    # 如果提供了新的配置，使用新配置创建模型
    if config is not None:
        model = LineageClassifier(
            config=config,
            num_classes=len(checkpoint['label_encoder'].classes_)
        ).to(device)
    else:
        model = LineageClassifier(
            config=checkpoint['config'],
            num_classes=len(checkpoint['label_encoder'].classes_)
        ).to(device)
    
    # 加载模型参数
    model.load_state_dict(checkpoint['model_state_dict'])
    
    # 确保优化器状态在CPU上
    optimizer_state = checkpoint['optimizer_state_dict']
    for state in optimizer_state['state'].values():
        for k, v in state.items():
            if isinstance(v, torch.Tensor):
                state[k] = v.cpu()
    
    return {
        'model': model,
        'optimizer_state': optimizer_state,
        'label_encoder': checkpoint['label_encoder'],
        'snp_encoder': checkpoint['snp_encoder'],
        'epoch': checkpoint['epoch'],
        'val_acc': checkpoint['val_acc'],
        'best_val_acc': checkpoint.get('best_val_acc', checkpoint['val_acc']),
        'config': checkpoint['config']
    }

def main():
    try:
        # 创建默认配置
        config = Config()
        
        # 初始化wandb
        run = wandb.init(
            project=config.wandb_config['project'],
            mode=config.wandb_config['mode']
        )
        
        # 打印原始参数
        print("\nOriginal parameters:")
        print(f"train_params: {config.train_params}")
        print(f"model_params: {config.model_params}")
        print(f"max_snps: {config.max_snps}")
        
        # 检查是否是sweep运行
        is_sweep_run = wandb.run.sweep_id is not None
        
        if is_sweep_run:
            # 如果是sweep运行，使用sweep参数更新配置
            print("\nUpdating parameters from sweep...")
            
            # 更新训练参数
            if hasattr(wandb.config, 'batch_size'):
                config.train_params['batch_size'] = wandb.config.batch_size
            if hasattr(wandb.config, 'learning_rate'):
                config.train_params['learning_rate'] = wandb.config.learning_rate
            
            # 更新模型参数
            if hasattr(wandb.config, 'hidden_size'):
                config.model_params['hidden_size'] = wandb.config.hidden_size
            if hasattr(wandb.config, 'num_layers'):
                config.model_params['num_layers'] = wandb.config.num_layers
            if hasattr(wandb.config, 'dropout'):
                config.model_params['dropout'] = wandb.config.dropout
            if hasattr(wandb.config, 'fc1_out'):
                config.model_params['fc1_out'] = wandb.config.fc1_out
            
            # 更新其他参数
            if hasattr(wandb.config, 'max_snps'):
                config.max_snps = wandb.config.max_snps
        else:
            # 如果不是sweep运行，使用本地配置更新wandb
            print("\nUsing local config parameters...")
            wandb.config.update({
                'batch_size': config.train_params['batch_size'],
                'learning_rate': config.train_params['learning_rate'],
                'num_layers': config.model_params['num_layers'],
                'hidden_size': config.model_params['hidden_size'],
                'fc1_out': config.model_params['fc1_out'],
                'dropout': config.model_params['dropout'],
                'max_snps': config.max_snps,
                'num_epochs': config.train_params['num_epochs']
            }, allow_val_change=True)
        
        # 打印更新后的参数
        print("\nUpdated parameters:")
        print(f"train_params: {config.train_params}")
        print(f"model_params: {config.model_params}")
        print(f"max_snps: {config.max_snps}")
        
        # 使用更新后的参数设置实验名称
        run.name = config.name
        
        # 读取数据
        sequence_lineage = pd.read_csv(config.data_path['sequence_lineage'])
        mutations = pd.read_csv(config.data_path['mutations'], sep='\t', names=['col1', 'col2', 'col3'])
        
        # 准备数据
        mutations['col3'] = mutations['col3'].fillna('').str.split(';')
        sequence_snp_dict = dict(zip(mutations['col2'], mutations['col3']))
        
        # 获取所有SNP列表和对应的支系，同时进行数据验证
        snp_lists = []
        valid_labels = []
        
        # 创建一个集合来存储已经见过的SNP序列
        seen_snp_sequences = set()
        
        for seq, lineage in zip(sequence_lineage['sequence'], sequence_lineage['lineage']):
            if seq in sequence_snp_dict:
                snp_list = sequence_snp_dict[seq]
                # 确保SNP列表不为空且包含有效数据
                if isinstance(snp_list, list) and any(snp_list):
                    # 将SNP列表转换为元组以便用作集合的元素
                    snp_tuple = tuple(sorted(snp_list))  # 排序以确保相同内容的列表被识别为相同
                    
                    # 只有当这个SNP序列之前没有出现过时才添加
                    if snp_tuple not in seen_snp_sequences:
                        seen_snp_sequences.add(snp_tuple)
                        snp_lists.append(snp_list)
                        valid_labels.append(lineage)
        
        print(f"原始序列数量: {len(sequence_lineage)}")
        print(f"去重后的有效序列数量: {len(snp_lists)}")
        print(f"重复序列数量: {len(sequence_lineage) - len(snp_lists)}")
        
        if not snp_lists:
            raise ValueError("No valid SNP data found after preprocessing")
        
        print(f"Processing {len(snp_lists)} valid sequences...")
        
        # 编码SNP和标签
        snp_encoder = SNPEncoder(max_snps=config.max_snps)
        label_encoder = LabelEncoder()
        
        # 使用并行处理替换原来的列表推导式
        encoded_snps = encode_snps_parallel(snp_lists, snp_encoder)
        encoded_labels = label_encoder.fit_transform(valid_labels)
        
        # 划分训练集、验证集和测试集
        X_train, X_temp, y_train, y_temp = train_test_split(
            encoded_snps, encoded_labels, test_size=0.4, random_state=42
        )
        
        # 将剩余的40%数据平均分配给验证集和测试集
        X_val, X_test, y_val, y_test = train_test_split(
            X_temp, y_temp, test_size=0.5, random_state=42
        )
        
        # 转换为PyTorch张量
        X_train = torch.FloatTensor(X_train).permute(0, 2, 1)  # 调整维度顺序为(batch, features, seq_len)
        y_train = torch.LongTensor(y_train)
        X_val = torch.FloatTensor(X_val).permute(0, 2, 1)
        y_val = torch.LongTensor(y_val)
        X_test = torch.FloatTensor(X_test).permute(0, 2, 1)
        y_test = torch.LongTensor(y_test)
        
        # 创建数据加载器
        train_dataset = SNPDataset(X_train, y_train)
        val_dataset = SNPDataset(X_val, y_val)    # 添加验证集
        test_dataset = SNPDataset(X_test, y_test)
        
        train_loader = DataLoader(
            train_dataset,
            batch_size=config.train_params['batch_size'],
            shuffle=True,
            num_workers=cpu_count(),
            pin_memory=True
        )
        
        val_loader = DataLoader(    # 添加验证集的DataLoader
            val_dataset,
            batch_size=config.train_params['batch_size'],
            shuffle=False,
            num_workers=cpu_count(),
            pin_memory=True
        )
        
        test_loader = DataLoader(
            test_dataset,
            batch_size=config.train_params['batch_size'],
            shuffle=False,
            num_workers=cpu_count(),
            pin_memory=True
        )
        
        # 初始化或加载模型
        device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        
        if config.model_config['load_model']:
            # 加载已有模型
            loaded = load_model(config.model_config['model_path'], device, config)
            model = loaded['model']
            label_encoder = loaded['label_encoder']
            snp_encoder = loaded['snp_encoder']
            start_epoch = loaded['epoch'] + 1
            best_test_acc = loaded['best_test_acc']
            
            if config.model_config['continue_training']:
                # 如果继续训练，决定使用哪个配置
                if config.model_config['use_loaded_config']:
                    print("\nUsing configuration from loaded model...")
                    # 更新当前配置为加载的模型配置
                    loaded_config = loaded['config']
                    config.train_params.update(loaded_config.train_params)
                    config.model_params.update(loaded_config.model_params)
                    config.max_snps = loaded_config.max_snps
                else:
                    print("\nUsing current configuration...")
                
                # 创建优化器
                optimizer = torch.optim.Adam(
                    model.parameters(), 
                    lr=config.train_params['learning_rate'],
                    capturable=True
                )
                
                # 如果使用加载的配置，也加载优化器状态
                if config.model_config['use_loaded_config']:
                    optimizer.load_state_dict(loaded['optimizer_state'])
                
                # 打印当前使用的配置
                print("\nTraining with the following parameters:")
                print(f"train_params: {config.train_params}")
                print(f"model_params: {config.model_params}")
                print(f"max_snps: {config.max_snps}")
            else:
                print("Model loaded for inference only")
                return
        else:
            # 创建新模型
            model = LineageClassifier(config, num_classes=len(label_encoder.classes_)).to(device)
            optimizer = torch.optim.Adam(
                model.parameters(),
                lr=config.train_params['learning_rate']
            )
            start_epoch = 0
            best_test_acc = 0
        
        # 记录模型架构到wandb
        wandb.watch(model)
        
        # 训练模型
        criterion = nn.CrossEntropyLoss()
        
        if config.model_config['continue_training'] or not config.model_config['load_model']:
            train_model(
                model=model,
                train_loader=train_loader,
                val_loader=val_loader,
                test_loader=test_loader,
                criterion=criterion,
                optimizer=optimizer,
                device=device,
                config=config,
                label_encoder=label_encoder,
                snp_encoder=snp_encoder,
                start_epoch=start_epoch,
                best_test_acc=best_test_acc
            )
        
        # 结束wandb运行
        wandb.finish()
        
    except KeyboardInterrupt:
        print("\n检测到中断信号，正在清理资源...")
        if 'run' in locals():
            run.finish()
    except Exception as e:
        print(f"\n发生错误: {str(e)}")
        if 'run' in locals():
            run.finish()
        raise
    finally:
        # 确保清理所有资源
        if 'run' in locals():
            run.finish()

# 如果要单独加载模型进行预测，可以使用以下函数
def load_model_and_predict(model_path, snp_list):
    """
    加载保存的模型并进行预测
    
    参数:
    model_path: 模型文件路径
    snp_list: 要预测的SNP列表
    
    返回:
    predicted_lineage: 预测的支系
    confidence: 预测的置信度
    """
    # 加载保存的模型和编码器
    checkpoint = torch.load(model_path)
    
    # 初始化模型
    device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
    model = LineageClassifier(
        config=checkpoint['config'],
        num_classes=len(checkpoint['label_encoder'].classes_)
    ).to(device)
    
    # 加载模型参数
    model.load_state_dict(checkpoint['model_state_dict'])
    label_encoder = checkpoint['label_encoder']
    snp_encoder = checkpoint['snp_encoder']
    
    return predict_lineage(model, snp_encoder, label_encoder, snp_list, device)

# 新增的可视化函数 =======================================================

def plot_loss_accuracy_curves(epochs, train_losses, val_losses, test_losses, 
                            train_accs, val_accs, test_accs, save_dir='figures', show=False):
    """绘制科研级损失和准确率曲线（单图双Y轴）"""
    # 输入验证
    assert len(epochs) == len(train_losses) == len(val_losses) == len(test_losses) == len(train_accs) == len(val_accs) == len(test_accs), \
        "所有输入列表长度必须一致"
    assert len(epochs) > 0, "至少需要一个epoch的数据"
    
    # 设置科研绘图样式
    plt.style.use('seaborn-v0_8-whitegrid')
    plt.rcParams.update({
        'font.family': ['DejaVu Sans', 'Arial', 'sans-serif'],  # 使用更通用的字体
        'font.size': 12,
        'axes.labelsize': 14,
        'axes.titlesize': 16,
        'xtick.labelsize': 12,
        'ytick.labelsize': 12,
        'figure.dpi': 300,
        'axes.linewidth': 1.2,
        'axes.spines.top': False,
        'axes.spines.right': False,
    })
    
    # 创建画布和双Y轴
    fig, ax1 = plt.subplots(figsize=(8, 6))  # 调整为更紧凑的比例
    ax2 = ax1.twinx()
    
    # 颜色定义（更协调的配色方案）
    colors = {
        'train_loss': '#1f77b4',  # 深蓝
        'val_loss': '#ff7f0e',   # 橙色
        'test_loss': '#ff7f0e',   # 橙色
        'train_acc': '#2ca02c',   # 绿色
        'val_acc': '#ff7f0e',   # 橙色
        'test_acc': '#d62728'     # 红色
    }
    
    # 绘制曲线
    l1, = ax1.plot(epochs, train_losses, color=colors['train_loss'], lw=2.5, 
                  linestyle='--', label='Train Loss', marker='o', markersize=4, alpha=0.85)
    l2, = ax1.plot(epochs, val_losses, color=colors['val_loss'], lw=2.5, 
                  linestyle='--', label='Val Loss', marker='s', markersize=4, alpha=0.85)
    l3, = ax1.plot(epochs, test_losses, color=colors['test_loss'], lw=2.5, 
                  linestyle='--', label='Test Loss', marker='d', markersize=4, alpha=0.85)
    l4, = ax2.plot(epochs, train_accs, color=colors['train_acc'], lw=2.5, 
                  linestyle='-', label='Train Acc', marker='^', markersize=4, alpha=0.85)
    l5, = ax2.plot(epochs, val_accs, color=colors['val_acc'], lw=2.5, 
                  linestyle='-', label='Val Acc', marker='o', markersize=4, alpha=0.85)
    l6, = ax2.plot(epochs, test_accs, color=colors['test_acc'], lw=2.5, 
                  linestyle='-', label='Test Acc', marker='d', markersize=4, alpha=0.85)
    
    # 设置坐标轴
    ax1.set_xlabel('Epoch', labelpad=15)
    ax1.set_ylabel('Loss', color=colors['train_loss'], labelpad=15)
    ax2.set_ylabel('Accuracy (%)', color=colors['train_acc'], labelpad=15)
    
    # 设置刻度颜色和样式
    ax1.tick_params(axis='y', colors=colors['train_loss'], direction='in')
    ax2.tick_params(axis='y', colors=colors['train_acc'], direction='in')
    ax1.tick_params(axis='x', direction='in')
    
    # 动态设置Y轴范围
    loss_min, loss_max = min(min(train_losses), min(val_losses), min(test_losses)), max(max(train_losses), max(val_losses), max(test_losses))
    acc_min, acc_max = min(min(train_accs), min(val_accs), min(test_accs)), max(max(train_accs), max(val_accs), max(test_accs))
    ax1.set_ylim(loss_min * 0.95, loss_max * 1.05)
    ax2.set_ylim(max(0, acc_min * 0.95), min(100, acc_max * 1.05))
    
    # 添加图例
    lines = [l1, l2, l3, l4, l5, l6]
    ax1.legend(lines, [line.get_label() for line in lines], 
              loc='upper center', bbox_to_anchor=(0.5, -0.15),
              ncol=6, frameon=True, edgecolor='black', fancybox=False,
              fontsize=10)
    
    # 添加网格线
    ax1.grid(True, linestyle='--', alpha=0.3, which='major')
    
    # 添加标题
    plt.title('Training and Testing Metrics', pad=20)
    
    # 优化布局
    plt.tight_layout()
    
    # 保存和显示
    os.makedirs(save_dir, exist_ok=True)
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    save_path = os.path.join(save_dir, f'loss_acc_curves_{timestamp}.pdf')
    plt.savefig(save_path, bbox_inches='tight', format='pdf', dpi=300)
    if show:
        plt.show()
    plt.close()

def plot_confusion_matrix(y_true, y_pred, label_encoder, top_n=10, 
                          save_dir='figures', show=False):
    """绘制前N个类别的混淆矩阵（增强验证）"""
    # 输入验证
    assert len(y_true) == len(y_pred), "真实标签和预测标签数量不一致"
    assert top_n > 0, "top_n必须大于0"
    if len(y_true) == 0:
        raise ValueError("输入数据不能为空")
    
    # 路径检查
    os.makedirs(save_dir, exist_ok=True)
    
    # 获取类别名称
    classes = label_encoder.classes_
    
    # 统计类别频率
    class_counts = np.bincount(y_true)
    top_classes = np.argsort(class_counts)[-top_n:][::-1]
    
    # 过滤数据
    mask = np.isin(y_true, top_classes)
    filtered_true = y_true[mask]
    filtered_pred = y_pred[mask]
    
    # 计算混淆矩阵
    cm = confusion_matrix(filtered_true, filtered_pred, labels=top_classes)
    cm = cm.astype('float') / cm.sum(axis=1)[:, np.newaxis]  # 归一化
    
    # 绘制热图
    plt.figure(figsize=(12, 10), dpi=300)
    sns.heatmap(cm, annot=True, fmt=".2f", cmap='Blues',
                xticklabels=label_encoder.inverse_transform(top_classes),
                yticklabels=label_encoder.inverse_transform(top_classes))
    
    plt.title(f'Confusion Matrix (Top {top_n} Classes)')
    plt.xlabel('Predicted Label')
    plt.ylabel('True Label')
    
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    save_path = os.path.join(save_dir, f'confusion_matrix_top{top_n}_{timestamp}.pdf')
    plt.savefig(save_path, bbox_inches='tight', format='pdf')
    if show:
        plt.show()
    plt.close()

def plot_top_k_accuracy(top_k_accs, save_dir='figures', show=False):
    """绘制符合科研标准的Top-K准确率柱状图"""
    # 添加输入验证
    required_keys = {1,3,5}
    if not all(k in top_k_accs for k in required_keys):
        missing = required_keys - set(top_k_accs.keys())
        raise ValueError(f"缺少必要的Top-K值: {missing}")
    
    os.makedirs(save_dir, exist_ok=True)
    
    # 设置科研绘图样式
    plt.style.use('seaborn-v0_8-paper')
    plt.rcParams.update({
        'font.size': 12,
        'axes.labelsize': 14,
        'axes.titlesize': 16,
        'xtick.labelsize': 12,
        'ytick.labelsize': 12,
        'font.family': 'DejaVu Sans',
        'figure.dpi': 300
    })
    
    # 创建数据
    k_values = sorted(top_k_accs.keys())
    acc_values = [top_k_accs[k] for k in k_values]
    
    # 确保只显示要求的Top-K值
    filtered_k = [k for k in k_values if k in required_keys]
    filtered_acc = [top_k_accs[k] for k in filtered_k]
    
    # 创建图表
    fig, ax = plt.subplots(figsize=(10, 6))
    bars = ax.bar(range(len(filtered_k)), filtered_acc, 
                 color='#2c7bb6', alpha=0.8, 
                 width=0.6, edgecolor='black')
    
    # 自定义坐标轴
    ax.set_xticks(range(len(filtered_k)))
    ax.set_xticklabels([f'Top-{k}' for k in filtered_k])
    ax.set_ylim(0, 100)
    ax.yaxis.grid(True, linestyle='--', alpha=0.6)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    
    # 添加数据标签
    for bar in bars:
        height = bar.get_height()
        ax.text(bar.get_x() + bar.get_width()/2., height-5,
                f'{height:.1f}%', ha='center', va='top',
                color='white', fontweight='bold', fontsize=12)
    
    # 添加标题和标签
    ax.set_title('Top-K Classification Accuracy', pad=20)
    ax.set_xlabel('Prediction Range', labelpad=10)
    ax.set_ylabel('Accuracy (%)', labelpad=10)
    
    # 优化布局
    plt.tight_layout()
    
    # 保存和显示
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    save_path = os.path.join(save_dir, f'top_k_accuracy_{timestamp}.pdf')
    plt.savefig(save_path, bbox_inches='tight', format='pdf')
    if show:
        plt.show()
    plt.close()

def plot_attention_heatmap(attention_weights, num_samples=50, 
                          save_dir='figures', show=False):
    """绘制注意力权重热图"""
    os.makedirs(save_dir, exist_ok=True)
    
    # 随机选择样本（增加到20个）
    sample_indices = np.random.choice(len(attention_weights), num_samples, replace=False)
    sampled_weights = attention_weights[sample_indices]
    
    # 调整画布尺寸和字体
    plt.figure(figsize=(20, 12), dpi=300)  # 增大画布尺寸
    sns.set(font_scale=1.2)  # 增大字体
    ax = sns.heatmap(sampled_weights, cmap='YlOrRd', 
                   xticklabels=20, yticklabels=False,  # 减少x轴标签密度
                   cbar_kws={'label': 'Attention Weight'})
    
    # 添加标签和标题
    ax.set_title('Attention Weights Distribution', pad=20, fontsize=18)
    ax.set_xlabel('SNP Position Index', labelpad=15, fontsize=16)
    ax.set_ylabel('Samples', labelpad=15, fontsize=16)
    
    # 调整颜色条
    cbar = ax.collections[0].colorbar
    cbar.ax.tick_params(labelsize=12)
    cbar.ax.set_ylabel('Attention Weight', rotation=270, labelpad=20, fontsize=14)
    
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    save_path = os.path.join(save_dir, f'attention_heatmap_{timestamp}.pdf')
    plt.savefig(save_path, bbox_inches='tight', format='pdf')
    if show:
        plt.show()
    plt.close()

if __name__ == '__main__':
    main() 


